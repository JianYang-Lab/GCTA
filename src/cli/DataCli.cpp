// Parser for the typed `data` command tree. It builds typed
// data commands directly; no legacy argv or legacy option map is constructed.

#include "cli/DataCli.h"

#include <CLI/CLI.hpp>

#include <charconv>
#include <cmath>
#include <limits>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

namespace cli {
namespace {

struct RegionOptionValues {
    std::vector<std::string> extract_region_snp_;
    std::vector<std::string> exclude_region_snp_;
    std::vector<int> extract_region_bp_;
    std::vector<int> exclude_region_bp_;
};

std::size_t given_count(const CLI::App& app, const std::string& name) {
    const CLI::Option* option = app.get_option_no_throw(name);
    return option == nullptr ? 0 : option->count();
}

void add_legacy_marker_options(CLI::App& app, DataCommand& command, RegionOptionValues& values) {
    app.add_option("--extract-snp", command.region_.extract_snp_, "Include only this SNP");
    app.add_option("--exclude-snp", command.region_.exclude_snp_, "Exclude this SNP");
    app.add_option("--extract-region-snp", values.extract_region_snp_,
                   "Include SNPs within a window of this SNP: name and kb")
        ->expected(2);
    app.add_option("--exclude-region-snp", values.exclude_region_snp_,
                   "Exclude SNPs within a window of this SNP: name and kb")
        ->expected(2);
    app.add_option("--extract-region-bp", values.extract_region_bp_,
                   "Include a position window: chromosome, position and kb")
        ->expected(3);
    app.add_option("--exclude-region-bp", values.exclude_region_bp_,
                   "Exclude a position window: chromosome, position and kb")
        ->expected(3);
}

CLI::App* add_genotype_action(CLI::App& app, const std::string& name, const std::string& description,
                              DataCommand& command, DosageOptionValues& dosage_values,
                              bool allow_dosage, bool allow_chr_range, bool allow_bgen_pgen = false) {
    CLI::App* action = app.add_subcommand(name, description);
    add_out_option(*action, command.runtime_);
    if (allow_dosage) {
        add_dosage_input_options(*action, command.input_, command.dosage_, dosage_values,
                                 allow_chr_range, allow_bgen_pgen);
    } else {
        add_genotype_input_options(*action, command.input_, allow_chr_range, allow_bgen_pgen);
    }
    if (allow_bgen_pgen) {
        // Genotype calling and QC of the raw flags; consumed by the BGEN
        // soft-call reader, bgen2bed and the transposed recode.
        action->add_flag("--dosage-call", command.dosage_call_, "Use dosage calls for BGEN soft genotypes");
        action->add_option("--hard-call-thresh", command.hard_call_thresh_,
                           "BGEN hard-call probability threshold")
            ->check(CLI::Range(0.0, 1.0));
        action->add_option("--info", command.info_score_, "Filter SNPs below this imputation INFO score")
            ->check(CLI::Range(0.0, 1.0));
        action->add_option("--dc", command.dos_dc_,
                           "Dosage compensation: -1 equal variance, 0 none, 1 full")
            ->check(CLI::IsMember({-1, 0, 1}));
    }
    add_autosome_num_option(*action, command.input_);
    add_update_sex_option(*action, command.input_);
    return action;
}

void add_geno_rate_option(CLI::App& action, DataCommand& command) {
    action.add_option("--geno", command.geno_rate_, "Minimum per-SNP genotype call rate")
        ->check(CLI::Range(0.0, 1.0));
}

void add_v2_metadata_options(CLI::App& action, DataCommand& command) {
    action.add_option("--bim", command.input_.bim_file_, "Override the BIM file of --bfile")
        ->check(CLI::ExistingFile);
    action.add_option("--fam", command.input_.fam_file_, "Override the FAM file of --bfile")
        ->check(CLI::ExistingFile);
    action.add_option("--pheno", command.pheno_.phenotype_file_, "Update phenotypes and filter missing values")
        ->check(CLI::ExistingFile);
    add_mpheno_option(action, command.pheno_);
}

void add_method_option(CLI::App& action, std::string& method) {
    action.add_option("--method", method, "Genotype recoding: raw, nomiss or std")
        ->check(CLI::IsMember({"raw", "nomiss", "std"}));
}

bool parse_integer(const std::string& text, int& value) {
    const char* const begin = text.data();
    const char* const end = begin + text.size();
    const std::from_chars_result result = std::from_chars(begin, end, value);
    return result.ec == std::errc() && result.ptr == end;
}

std::string region_snp_error(const CLI::App& used, const std::string& flag,
                             const std::vector<std::string>& values,
                             std::string& snp, int& window_kb) {
    if (given_count(used, flag) == 0) return "";
    snp = values.at(0);
    if (!parse_integer(values.at(1), window_kb) || window_kb < 1 || window_kb > 100000) {
        return flag + " window must be an integer in [1, 100000] kb";
    }
    return "";
}

std::string region_bp_error(const CLI::App& used, const std::string& flag,
                            const std::vector<int>& values, int& chromosome,
                            int& position, int& window_kb) {
    if (given_count(used, flag) == 0) return "";
    chromosome = values.at(0);
    position = values.at(1);
    window_kb = values.at(2);
    if (chromosome < 1 || chromosome > 100) return flag + " chromosome must be in [1, 100]";
    if (window_kb < 1 || window_kb > 100000) {
        return flag + " window must be an integer in [1, 100000] kb";
    }
    return "";
}

std::string resolve_regions(const CLI::App& used, const RegionOptionValues& values,
                            DataRegionOptions& region) {
    if (given_count(used, "--extract-snp") > 0 && given_count(used, "--extract-region-snp") > 0) {
        return "--extract-snp and --extract-region-snp are mutually exclusive";
    }
    if (given_count(used, "--exclude-snp") > 0 && given_count(used, "--exclude-region-snp") > 0) {
        return "--exclude-snp and --exclude-region-snp are mutually exclusive";
    }

    std::string error = region_snp_error(used, "--extract-region-snp", values.extract_region_snp_,
                                         region.extract_region_snp_, region.extract_region_snp_kb_);
    if (error.empty()) {
        error = region_snp_error(used, "--exclude-region-snp", values.exclude_region_snp_,
                                 region.exclude_region_snp_, region.exclude_region_snp_kb_);
    }
    if (error.empty()) {
        error = region_bp_error(used, "--extract-region-bp", values.extract_region_bp_,
                                region.extract_region_chr_, region.extract_region_bp_,
                                region.extract_region_kb_);
    }
    if (error.empty()) {
        error = region_bp_error(used, "--exclude-region-bp", values.exclude_region_bp_,
                                region.exclude_region_chr_, region.exclude_region_bp_,
                                region.exclude_region_kb_);
    }
    if (!error.empty()) return error;

    int shared_window = 0;
    for (int window : {region.extract_region_snp_kb_, region.exclude_region_snp_kb_,
                       region.extract_region_kb_, region.exclude_region_kb_}) {
        if (window == 0) continue;
        if (shared_window != 0 && window != shared_window) {
            return "all region windows must use the same kb value";
        }
        shared_window = window;
    }
    return "";
}

bool has_legacy_marker_filter(const CLI::App& used) {
    for (const std::string& flag : {"--extract-snp", "--exclude-snp", "--extract-region-snp",
                                    "--exclude-region-snp", "--extract-region-bp",
                                    "--exclude-region-bp"}) {
        if (given_count(used, flag) > 0) return true;
    }
    return false;
}

std::string float_error(const CLI::App& used, const DataCommand& command) {
    if (given_count(used, "--maf") > 0 &&
        (!std::isfinite(command.input_.maf_) || command.input_.maf_ < 0.0 ||
         command.input_.maf_ > 0.5)) {
        return "--maf must be a finite value in [0, 0.5]";
    }
    if (given_count(used, "--max-maf") > 0 &&
        (!std::isfinite(command.input_.max_maf_) || command.input_.max_maf_ <= 0.0 ||
         command.input_.max_maf_ > 0.5)) {
        return "--max-maf must be a finite value in (0, 0.5]";
    }
    if (given_count(used, "--geno") > 0 &&
        (!std::isfinite(command.geno_rate_) || command.geno_rate_ < 0.0 ||
         command.geno_rate_ > 1.0)) {
        return "--geno must be a finite value in [0, 1]";
    }
    if (given_count(used, "--imput-rsq") > 0 &&
        (!std::isfinite(command.dosage_.imput_rsq_) || command.dosage_.imput_rsq_ < 0.0 ||
         command.dosage_.imput_rsq_ > 1.0)) {
        return "--imput-rsq must be a finite value in [0, 1]";
    }
    if (given_count(used, "--gencall") > 0 &&
        (!std::isfinite(command.gencall_) || command.gencall_ < 0.0 || command.gencall_ > 1.0)) {
        return "--gencall must be a finite value in [0, 1]";
    }
    return "";
}

DataRecodeMethod recode_method(const std::string& method) {
    if (method == "nomiss") return DataRecodeMethod::Nomiss;
    if (method == "std") return DataRecodeMethod::Std;
    return DataRecodeMethod::Raw;
}

std::string validate_command(const CLI::App& used, DataCommand& command) {
    std::string error = float_error(used, command);
    if (!error.empty()) return error;

    const bool dosage_given = !command.dosage_.dose_file_.empty();
    const bool bgen_given = command.input_.has_bgen_input();
    const bool pgen_given = command.input_.has_pgen_input();
    if (!bgen_given && !command.input_.sample_file_.empty()) {
        return "--sample requires a BGEN input: pass --bgen <file> or --mbgen <list>";
    }
    if (bgen_given && command.input_.sample_file_.empty()) {
        return "--bgen and --mbgen require the sample information file: pass --sample <file>";
    }
    if (bgen_given && dosage_given) {
        return "--bgen and --mbgen are not valid with dosage input";
    }
    if (command.action_ == DataAction::MakeBed && pgen_given) {
        return "--pfile, --bpfile, --mpfile and --mbpfile do not support make-bed";
    }
    if (command.action_ == DataAction::MakeBed && !command.input_.mbgen_file_.empty()) {
        return "--mbgen does not support make-bed: pass a single --bgen file";
    }
    if (!dosage_given &&
        (given_count(used, "--imput-rsq") > 0 || given_count(used, "--update-imput-rsq") > 0)) {
        return "--imput-rsq and --update-imput-rsq require dosage input";
    }
    if (dosage_given && (given_count(used, "--chr") > 0 || given_count(used, "--autosome") > 0)) {
        return "--chr and --autosome are not valid with dosage input";
    }
    if (dosage_given) {
        for (const std::string& flag : {"--extract-region-snp", "--exclude-region-snp",
                                        "--extract-region-bp", "--exclude-region-bp"}) {
            if (given_count(used, flag) > 0) return flag + " is not valid with dosage input";
        }
    }
    if (given_count(used, "--mpheno") > 0 && command.pheno_.phenotype_file_.empty()) {
        return "--mpheno requires --pheno";
    }
    if (given_count(used, "--mpheno") > 0 && command.pheno_.selected_trait_ < 1) {
        return "--mpheno must be an integer >= 1";
    }
    if (!command.input_.mbfile_.empty() &&
        (given_count(used, "--bim") > 0 || given_count(used, "--fam") > 0)) {
        return "--bim and --fam require --bfile; they are not valid with --mbfile";
    }
    const bool metadata_given = given_count(used, "--bim") > 0 || given_count(used, "--fam") > 0 ||
                                given_count(used, "--pheno") > 0 || given_count(used, "--mpheno") > 0;
    if (command.action_ == DataAction::MakeBed && metadata_given &&
        (dosage_given || has_legacy_marker_filter(used) || bgen_given)) {
        return "--bim, --fam, --pheno and --mpheno require the v2 PLINK make-bed path";
    }
    // main() registers Marker before choosing v2 or legacy dispatch, so this
    // dynamic chromosome bound applies even when a data action later uses the
    // shared legacy loader.
    if (given_count(used, "--chr") > 0 &&
        command.input_.chr_end_ > command.input_.autosome_num_ + 4) {
        return "--chr exceeds the Marker chromosome range for --autosome-num";
    }
    if ((command.action_ == DataAction::FrequencyX || command.action_ == DataAction::SumGenoX) &&
        (given_count(used, "--chr") > 0 || given_count(used, "--autosome") > 0)) {
        return "X-chromosome actions do not accept --chr or --autosome";
    }
    if (command.action_ == DataAction::Recode && dosage_given &&
        command.recode_method_ == DataRecodeMethod::Std) {
        return "--method std is not valid with dosage input";
    }
    if (command.action_ == DataAction::MakeBed && command.input_.chr_range_.size() > 1 &&
        has_legacy_marker_filter(used)) {
        return "a chromosome range cannot be combined with single-SNP or region filters";
    }
    return "";
}

} // namespace

DataParseResult parse_data_command(int argc, char* argv[]) {
    DataParseResult result;
    DataCommand& command = result.command_;

    CLI::App app{"Genotype conversion, frequency and raw-data tools", "gcta64 data"};
    app.require_subcommand(1);

    DosageOptionValues dosage_values;
    RegionOptionValues region_values;
    std::string recode_method_name = "raw";
    std::string transposed_method_name = "nomiss";

    CLI::App* make_bed = add_genotype_action(app, "make-bed", "Write PLINK binary genotypes", command,
                                             dosage_values, true, true, true);
    add_legacy_marker_options(*make_bed, command, region_values);
    add_v2_metadata_options(*make_bed, command);
    add_threads_option(*make_bed, command.runtime_);

    CLI::App* frequency = add_genotype_action(app, "freq", "Compute allele frequencies", command,
                                              dosage_values, false, true, true);
    add_geno_rate_option(*frequency, command);
    add_v2_metadata_options(*frequency, command);
    add_threads_option(*frequency, command.runtime_);

    CLI::App* frequency_v1 = add_genotype_action(app, "freq-v1", "Write legacy allele frequencies",
                                                 command, dosage_values, true, false);
    add_legacy_marker_options(*frequency_v1, command, region_values);
    add_threads_option(*frequency_v1, command.runtime_);

    CLI::App* frequency_x = add_genotype_action(app, "freq-x", "Compute X-chromosome allele frequencies",
                                                command, dosage_values, false, true, true);
    add_geno_rate_option(*frequency_x, command);
    add_v2_metadata_options(*frequency_x, command);
    add_threads_option(*frequency_x, command.runtime_);

    CLI::App* recode = add_genotype_action(app, "recode", "Write an individual-major genotype matrix",
                                           command, dosage_values, true, false);
    add_legacy_marker_options(*recode, command, region_values);
    add_method_option(*recode, recode_method_name);
    add_threads_option(*recode, command.runtime_);

    CLI::App* recode_transposed = add_genotype_action(
        app, "recode-transposed", "Write a marker-major genotype matrix", command,
        dosage_values, false, true, true);
    add_method_option(*recode_transposed, transposed_method_name);
    add_geno_rate_option(*recode_transposed, command);
    add_v2_metadata_options(*recode_transposed, command);
    add_threads_option(*recode_transposed, command.runtime_);

    CLI::App* sum_geno_x = add_genotype_action(app, "sum-geno-x", "Summarize X-chromosome genotypes by sex",
                                               command, dosage_values, false, true);
    add_v2_metadata_options(*sum_geno_x, command);
    add_threads_option(*sum_geno_x, command.runtime_);

    CLI::App* raw_illumina = app.add_subcommand("raw-illumina", "Convert raw Illumina reports to PED/MAP");
    add_out_option(*raw_illumina, command.runtime_);
    raw_illumina->add_option("file-list", command.raw_file_list_, "File of raw Illumina report filenames")
        ->required()
        ->check(CLI::ExistingFile);
    raw_illumina->add_option("summary", command.raw_summary_file_, "Raw Illumina SNP summary file")
        ->required()
        ->check(CLI::ExistingFile);
    raw_illumina->add_option("--gencall", command.gencall_, "Minimum GenCall score")
        ->check(CLI::Range(0.0, 1.0));
    add_threads_option(*raw_illumina, command.runtime_);

    // The standalone covariate diagnostic of the raw --test-covar spelling:
    // template file plus the covariate slice only, no genotype/phenotype
    // input, so the diagnostic can run before any genotype data exists.
    CLI::App* test_covar = app.add_subcommand("test-covar", "Print the raw and mapped covariate matrices of a template file");
    add_out_option(*test_covar, command.runtime_);
    test_covar->add_option("template", command.test_covar_.template_file_, "File of FID/IID sample IDs to diagnose")
        ->required()
        ->check(CLI::ExistingFile);
    test_covar->add_option("--qcovar", command.test_covar_.qcovar_file_, "File of quantitative covariates")
        ->check(CLI::ExistingFile);
    test_covar->add_option("--covar", command.test_covar_.covar_file_, "File of discrete covariates")
        ->check(CLI::ExistingFile);
    test_covar->add_option("--rcovar", command.test_covar_.rcovar_file_,
                           "File of covariates modelled together with the marker")
        ->check(CLI::ExistingFile);
    test_covar->add_option("--envir", command.test_covar_.envir_file_, "File of environmental variables")
        ->check(CLI::ExistingFile);
    test_covar->add_option("--covar-maxlevel", command.test_covar_.max_level_,
                           "Maximum number of levels of a discrete covariate")
        ->check(CLI::Range(1, std::numeric_limits<int>::max()));
    add_threads_option(*test_covar, command.runtime_);

    const std::vector<std::pair<CLI::App*, DataAction>> actions = {
        {make_bed, DataAction::MakeBed},
        {frequency, DataAction::Frequency},
        {frequency_v1, DataAction::FrequencyV1},
        {frequency_x, DataAction::FrequencyX},
        {recode, DataAction::Recode},
        {recode_transposed, DataAction::RecodeTransposed},
        {sum_geno_x, DataAction::SumGenoX},
        {raw_illumina, DataAction::RawIllumina},
        {test_covar, DataAction::TestCovar},
    };

    try {
        app.parse(argc, argv);
    } catch (const CLI::ParseError& error) {
        result.exit_code_ = error.get_exit_code();
        if (result.exit_code_ != 0) {
            result.exit_code_ = 2;
            result.error_message_ = error.what();
            return result;
        }
        const CLI::App* helped = &app;
        for (const auto& [action, action_id] : actions) {
            if (action->get_option("--help")->count() > 0) helped = action;
        }
        result.help_text_ = helped->help();
        return result;
    }

    CLI::App* used = nullptr;
    int parsed_actions = 0;
    for (const auto& [action, action_id] : actions) {
        if (!action->parsed()) continue;
        used = action;
        command.action_ = action_id;
        ++parsed_actions;
    }
    if (parsed_actions != 1 || used == nullptr) {
        result.exit_code_ = 2;
        result.error_message_ = "data requires exactly one action";
        return result;
    }

    resolve_dosage_input(dosage_values, command.dosage_);
    if (!command.input_.chr_range_.empty()) {
        command.input_.chr_ = command.input_.chr_range_.front();
        command.input_.chr_end_ = command.input_.chr_range_.back();
    } else if (command.input_.chr_ > 0) {
        command.input_.chr_end_ = command.input_.chr_;
    }
    if (used == recode) command.recode_method_ = recode_method(recode_method_name);
    if (used == recode_transposed) command.recode_method_ = recode_method(transposed_method_name);

    std::string error = resolve_regions(*used, region_values, command.region_);
    if (error.empty()) error = validate_command(*used, command);
    if (!error.empty()) {
        result.exit_code_ = 2;
        result.error_message_ = error;
        return result;
    }

    result.should_run_ = true;
    return result;
}

} // namespace cli

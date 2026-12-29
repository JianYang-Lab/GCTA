// Parser for the typed `grm` command tree. It builds a typed
// cli::GrmCommand with CLI11 and never serializes canonical legacy argv.

#include "cli/GrmCli.h"

#include "cli/CliParseUtils.h"

#include <CLI/CLI.hpp>

#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace cli {
namespace {

// The legacy --rm-high-ld window is (0, 1) exclusive; the default stays the
// unset -1 marker that the runner feeds to the GenotypeData constructor.
std::string rm_high_ld_error(double rm_high_ld) {
    if (std::isfinite(rm_high_ld) && rm_high_ld > 0.0 && rm_high_ld < 1.0) return "";
    return "--rm-high-ld must be a finite value in (0, 1)";
}

std::string cutoff_error(double cutoff) {
    if (std::isfinite(cutoff) && cutoff >= 0.0 && cutoff <= 2.0) return "";
    return "GRM cutoff must be a finite value in [0, 2]";
}

std::string adjustment_error(double factor) {
    if (std::isfinite(factor) && factor >= 0.0 && factor <= 1.0) return "";
    return "--grm-adj must be a finite value in [0, 1]";
}

std::string big_k_threshold_error(double threshold) {
    if (std::isfinite(threshold) && threshold >= 0.0 && threshold <= 1.0) return "";
    return "--threshold must be a finite value in [0, 1]";
}

std::string finite_option_error(const std::string& name, double value) {
    if (std::isfinite(value)) return "";
    return name + " must be a finite value";
}

std::string partition_output_prefix(const std::string& out, int num_parts, int part) {
    const std::string total = std::to_string(num_parts);
    const std::string current = std::to_string(part);
    return out + ".part_" + total + "_" + std::string(total.length() - current.length(), '0') + current;
}

void add_input_format(CLI::App& app, std::string& input_format) {
    app.add_option("--input-format", input_format, "GRM file format: binary or gz")
        ->check(CLI::IsMember({"binary", "gz"}));
}

void add_output_format(CLI::App& app, std::string& output_format) {
    app.add_option("--output-format", output_format, "GRM output format: binary or gz")
        ->check(CLI::IsMember({"binary", "gz"}));
}

void add_single_grm(CLI::App& app, GrmInputOptions& options) {
    app.add_option("--grm", options.grm_file_, "GRM file prefix")->required();
}

void add_multi_grm(CLI::App& app, GrmInputOptions& options) {
    app.add_option("--mgrm", options.grm_file_, "File of GRM file prefixes")->required();
}

} // namespace

GrmParseResult parse_grm_command(int argc, char* argv[]) {
    GrmParseResult result;
    GrmCommand& command = result.command_;

    CLI::App app{"GRM construction and input operations", "gcta grm"};
    app.require_subcommand(1);
    std::string input_format = "binary";
    std::string output_format = "binary";
    std::vector<int> partition;
    std::vector<double> sparse_cutoff;
    DosageOptionValues dosage_values;
    RegionFilterValues region_values;
    bool raw_full_sample = false;

    auto* build = app.add_subcommand("build", "Build a genetic relationship matrix (GRM)");
    // Translator-only marker for bare Raw v2 triggers. It stays out of help
    // and config files, and never contributes a partition suffix.
    build->add_flag("--raw-full-sample", raw_full_sample, "Internal full-sample v2 construction marker")
        ->group("")
        ->configurable(false);
    add_out_option(*build, command.runtime_);
    // The dosage sources run the GenotypeData-backed workflow like the raw
    // --make-grm; BGEN/PGEN select the v2 BLAS builder automatically.
    add_dosage_input_options(*build, command.input_, command.dosage_, dosage_values, false, true,
                             true);
    add_update_sex_option(*build, command.input_);
    add_region_filter_options(*build, command.region_, region_values);
    add_threads_option(*build, command.runtime_);
    build->add_option("--algorithm", command.algorithm_,
                      "Standardization algorithm: 0 VanRaden, 1 Yang et al.")
        ->check(CLI::IsMember({0, 1}));
    build->add_flag("--dominance", command.dominance_, "Build the dominance relationship matrix");
    build->add_flag("--xchr", command.xchr_, "Build the X-chromosome GRM");
    build->add_flag("--inbred", command.inbred_, "Halve the diagonal for fully inbred samples");
    build->add_option("--subpopulation-file", command.subpopulation_file_,
                      "File of FID, IID and subpopulation label rows to standardize within")
        ->check(CLI::ExistingFile);
    build->add_flag("--f3-diagonal", command.diagonal_f3_, "Use the F^3 estimator on the diagonal");
    add_output_format(*build, output_format);
    build->add_option("--rm-high-ld", command.rm_high_ld_,
                      "r^2 cutoff for the high-LD marker window, in (0, 1)");
    build->add_option("--part", partition, "Total partition count and 1-based partition index for partitioned GRM construction")
        ->expected(2)
        ->check(CLI::Range(1, std::numeric_limits<int>::max()));
    build->add_option("--sparse-cutoff", sparse_cutoff,
                      "Write a sparse GRM above this cutoff (default 0.05 when given without a value)")
        ->expected(0, 1);
    build->add_option("--geno", command.geno_rate_, "Genotype missingness threshold (with --part, --sparse-cutoff, BGEN or PGEN)")
        ->check(CLI::Range(0.0, 1.0));
    build->add_flag("--dosage-call", command.dosage_call_, "Use dosage calls for BGEN soft genotypes");
    build->add_option("--hard-call-thresh", command.hard_call_thresh_,
                      "BGEN hard-call probability threshold")
        ->check(CLI::Range(0.0, 1.0));
    build->add_option("--info", command.info_score_, "Filter SNPs below this imputation INFO score")
        ->check(CLI::Range(0.0, 1.0));
    build->add_option("--dc", command.dos_dc_, "Dosage compensation: -1 equal variance, 0 none, 1 full")
        ->check(CLI::IsMember({-1, 0, 1}));
    add_autosome_num_option(*build, command.input_);
    build->add_option("--xchr-dc", command.xchr_dosage_compensation_,
                      "X-chromosome dosage compensation: 0 none, 1 full")
        ->check(CLI::IsMember({0, 1}));
    build->add_option("--device", command.device_, "Compute device for GRM construction: cpu, cuda or metal")
        ->check(CLI::IsMember({"cpu", "cuda", "metal"}));
    build->add_option("--gpu-id", command.gpu_id_, "GPU device index (used with --device cuda or metal)")
        ->check(CLI::NonNegativeNumber);

    auto* convert = app.add_subcommand("convert", "Convert one GRM between binary and gzip formats");
    add_out_option(*convert, command.runtime_);
    add_single_grm(*convert, command.grm_);
    add_input_format(*convert, input_format);
    add_output_format(*convert, output_format);
    add_threads_option(*convert, command.runtime_);

    auto* write = app.add_subcommand("write", "Manipulate and write one GRM or a merged GRM list");
    add_out_option(*write, command.runtime_);
    add_grm_input_options(*write, command.grm_, input_format);
    add_output_format(*write, output_format);
    add_threads_option(*write, command.runtime_);

    auto* merge = app.add_subcommand("merge", "Merge a list of GRMs over their common individuals");
    add_out_option(*merge, command.runtime_);
    add_multi_grm(*merge, command.grm_);
    add_input_format(*merge, input_format);
    add_output_format(*merge, output_format);
    add_threads_option(*merge, command.runtime_);

    auto* align = app.add_subcommand("align", "Align a list of GRMs over their common individuals");
    add_out_option(*align, command.runtime_);
    add_multi_grm(*align, command.grm_);
    add_input_format(*align, input_format);
    add_threads_option(*align, command.runtime_);

    auto* prune_big_k = app.add_subcommand("prune-big-k", "Zero small off-diagonal GRM values");
    add_out_option(*prune_big_k, command.runtime_);
    add_single_grm(*prune_big_k, command.grm_);
    add_input_format(*prune_big_k, input_format);
    add_output_format(*prune_big_k, output_format);
    prune_big_k->add_option("--threshold", command.big_k_threshold_, "Off-diagonal pruning threshold")
        ->required()
        ->check(CLI::Range(0.0, 1.0));
    prune_big_k->add_flag("--sparse", command.big_k_sparse_, "Write retained pairs as sparse text (.grm.sp)");
    prune_big_k->add_option("--set-value", command.big_k_value_,
                            "Replace retained values instead of preserving them");
    add_sample_filter_options(*prune_big_k, command.grm_);
    add_threads_option(*prune_big_k, command.runtime_);

    auto* pca = app.add_subcommand("pca", "Principal component analysis of one GRM or a merged GRM list");
    add_out_option(*pca, command.runtime_);
    pca->add_option("pcs", command.pc_count_, "Number of principal components to write (default 20)");
    add_grm_file_options(*pca, command.grm_);
    add_input_format(*pca, input_format);
    pca->add_option("--grm-cutoff", command.grm_.cutoff_,
                    "Remove individuals with a relatedness above this cutoff")
        ->check(CLI::Range(0.0, 2.0));
    add_sample_filter_options(*pca, command.grm_);
    add_threads_option(*pca, command.runtime_);
    pca->add_option("--device", command.device_, "Compute device for PCA eigendecomposition: cpu or cuda")
        ->check(CLI::IsMember({"cpu", "cuda"}));
    pca->add_option("--gpu-id", command.gpu_id_, "CUDA device index (used with --device cuda)")
        ->check(CLI::NonNegativeNumber);

    auto* cutoff = app.add_subcommand("cutoff", "Prune related individuals from a binary GRM");
    add_out_option(*cutoff, command.runtime_);
    add_single_grm(*cutoff, command.grm_);
    cutoff->add_option("--grm-cutoff", command.grm_.cutoff_,
                       "Remove individuals with a relatedness above this cutoff")
        ->required()
        ->check(CLI::Range(0.0, 2.0));
    cutoff->add_flag("--cutoff-detail", command.cutoff_detail_,
                     "Write related pairs and retained singleton IDs");
    add_sample_filter_options(*cutoff, command.grm_);
    add_threads_option(*cutoff, command.runtime_);

    auto* singleton = app.add_subcommand("singleton", "Write singleton IDs after relatedness pruning");
    add_out_option(*singleton, command.runtime_);
    add_single_grm(*singleton, command.grm_);
    singleton->add_option("cutoff", command.grm_.cutoff_, "Relatedness cutoff")
        ->required()
        ->check(CLI::Range(0.0, 2.0));
    add_sample_filter_options(*singleton, command.grm_);
    add_threads_option(*singleton, command.runtime_);

    auto* unify = app.add_subcommand("unify", "Unify binary GRMs onto common sample IDs");
    add_out_option(*unify, command.runtime_);
    add_multi_grm(*unify, command.grm_);
    add_sample_filter_options(*unify, command.grm_);
    add_threads_option(*unify, command.runtime_);

    auto* subtract = app.add_subcommand("subtract", "Subtract the second of two binary GRMs from the first");
    add_out_option(*subtract, command.runtime_);
    add_multi_grm(*subtract, command.grm_);
    add_threads_option(*subtract, command.runtime_);

    const std::vector<CLI::App*> actions = {build, convert, write, merge, align, prune_big_k,
                                            pca, cutoff, singleton, unify, subtract};
    if (!parse_app_with_help(app, argc, argv, actions, result.exit_code_, result.help_text_,
                             result.error_message_)) {
        return result;
    }

    CLI::App* used = nullptr;
    if (!find_parsed_subcommand(actions, "grm requires exactly one action", used,
                                result.error_message_)) {
        result.exit_code_ = 2;
        return result;
    }

    command.output_binary_ = output_format == "binary";
    command.grm_.input_binary_ = input_format == "binary";
    if (used == write || used == pca) {
        command.grm_.multi_grm_ = used->get_option("--mgrm")->count() > 0;
    } else if (used == merge || used == align || used == unify || used == subtract) {
        command.grm_.multi_grm_ = true;
    }

    // Range validators cannot see through NaN, so every explicit real is also
    // checked for finiteness before the runtime opens its log or reads data.
    std::string error;
    resolve_dosage_input(dosage_values, command.dosage_);
    if (used == build) {
        command.action_ = GrmAction::Build;
        const bool has_partition = build->get_option("--part")->count() > 0;
        const bool has_sparse_cutoff = build->get_option("--sparse-cutoff")->count() > 0;
        command.use_v2_module_ = has_partition || has_sparse_cutoff || raw_full_sample;
        command.sparse_output_ = has_sparse_cutoff;
        // BGEN/PGEN input only exists in the v2 BLAS builder; select it
        // automatically without a part suffix on the output prefix. The
        // dosage sources keep the GenotypeData workflow.
        const bool dosage_given = !command.dosage_.dose_file_.empty();
        if (command.input_.has_bgen_input() || command.input_.has_pgen_input()) {
            command.use_v2_module_ = true;
        }
        if (dosage_given && (command.input_.has_bgen_input() || command.input_.has_pgen_input())) {
            // Reuse the group slot: the source flags are mutually exclusive,
            // so this only fires on a future regression.
            error = "dosage input is not valid with BGEN or PGEN input";
        }
        // The legacy PLINK workflow applies the region filters through the
        // shared loader; the dosage branch only handles the single-SNP pair,
        // and the v2 builder never reads any of them.
        if (error.empty()) error = resolve_region_filters(*build, region_values, command.region_);
        if (error.empty() && dosage_given) {
            for (const std::string& flag : {"--extract-region-snp", "--exclude-region-snp",
                                            "--extract-region-bp", "--exclude-region-bp"}) {
                if (given_count(*build, flag) > 0) {
                    error = flag + " is not valid with dosage input";
                    break;
                }
            }
        }
        // The dosage runner picks the GenotypeData workflow, which builds one
        // complete GRM and never reads partition or sparse state.
        if (error.empty() && dosage_given) {
            for (const std::string& flag : {"--part", "--sparse-cutoff"}) {
                if (given_count(*build, flag) > 0) {
                    error = flag + " is not valid with dosage input";
                    break;
                }
            }
        }
        if (error.empty() && command.use_v2_module_) {
            for (const std::string& flag : {"--extract-snp", "--exclude-snp", "--extract-region-snp",
                                            "--exclude-region-snp", "--extract-region-bp",
                                            "--exclude-region-bp"}) {
                if (given_count(*build, flag) > 0) {
                    error = flag + " is not valid with --part, --sparse-cutoff, BGEN or PGEN input";
                    break;
                }
            }
        }
        if (has_partition) {
            command.num_parts_ = partition[0];
            command.part_ = partition[1];
        }
        if (has_sparse_cutoff && !build->get_option("--sparse-cutoff")->results().empty() &&
            !build->get_option("--sparse-cutoff")->results()[0].empty()) {
            command.sparse_cutoff_ = sparse_cutoff[0];
        }

        // Every branch assigns error, so a valid --rm-high-ld would clear an
        // earlier message (a region filter the chosen branch cannot apply).
        if (error.empty()) {
            if (command.xchr_ && command.dominance_) {
                error = "--xchr is not valid with --dominance: the dominance matrix cannot be "
                        "computed for the X chromosome";
            } else if (has_partition && command.part_ > command.num_parts_) {
                error = "--part requires the partition index not to exceed the total partition count";
            } else if (build->get_option("--rm-high-ld")->count() > 0) {
                error = rm_high_ld_error(command.rm_high_ld_);
            }
        }
        if (error.empty() && has_sparse_cutoff) {
            error = finite_option_error("--sparse-cutoff", command.sparse_cutoff_);
        }
        if (error.empty() && build->get_option("--geno")->count() > 0) {
            error = finite_option_error("--geno", command.geno_rate_);
        }
        if (error.empty()) error = validate_maf_options(*build, command.input_);
        if (error.empty() && command.use_v2_module_) {
            const std::vector<std::string> legacy_only_options = {
                "--inbred", "--f3-diagonal", "--subpopulation-file", "--rm-high-ld"};
            for (const std::string& name : legacy_only_options) {
                if (build->get_option(name)->count() > 0) {
                    error = name + " is not supported with --part, --sparse-cutoff, BGEN or PGEN input";
                    break;
                }
            }
            if (error.empty() && command.input_.has_bgen_input() &&
                command.input_.sample_file_.empty()) {
                error = "--bgen and --mbgen require the sample information file: pass --sample <file>";
            }
            if (error.empty() && !command.output_binary_) {
                error = "--output-format gz is not supported with --part, --sparse-cutoff, BGEN or PGEN input";
            }
            if (error.empty() && build->get_option("--xchr-dc")->count() > 0 && !command.xchr_) {
                error = "--xchr-dc requires --xchr";
            }
            if (error.empty() && build->get_option("--dc")->count() > 0 &&
                build->get_option("--xchr-dc")->count() > 0 &&
                command.dos_dc_ != command.xchr_dosage_compensation_) {
                error = "--dc and --xchr-dc cannot be combined with different values";
            }
            if (error.empty() && !command.xchr_ && command.input_.chr_ > command.input_.autosome_num_) {
                error = "the chromosome for an additive partitioned/BGEN/PGEN GRM must be within the autosomes";
            }
            if (error.empty() && command.xchr_ && command.input_.autosome_ &&
                command.input_.chr_ > command.input_.autosome_num_) {
                error = "--autosome requires the chromosome for an X-chromosome GRM to be within the autosomes";
            }
        } else if (error.empty()) {
            const std::vector<std::string> v2_only_options = {"--geno", "--autosome-num", "--xchr-dc",
                                                              "--dc", "--info", "--dosage-call",
                                                              "--hard-call-thresh"};
            for (const std::string& name : v2_only_options) {
                if (build->get_option(name)->count() > 0) {
                    error = name + " requires --part, --sparse-cutoff or BGEN/PGEN input";
                    break;
                }
            }
        }
        if (error.empty() && build->get_option("--gpu-id")->count() > 0 && command.device_ != "cuda" &&
            command.device_ != "metal") {
            error = "--gpu-id requires --device cuda or --device metal";
        }
        // ADR 0003 requires the dosage-quality options to have a dosage
        // source; the chromosome and dominance rules of the other families do
        // not apply to GRM, whose dosage branch supports dominance.
        if (error.empty()) error = validate_dosage_quality_options(*build, dosage_values);
    } else if (used == convert) {
        command.action_ = GrmAction::Convert;
    } else if (used == write) {
        command.action_ = GrmAction::Write;
        if (command.grm_.multi_grm_ && write->get_option("--grm-cutoff")->count() > 0) {
            error = "--grm-cutoff cannot be used in combination with --mgrm";
        } else if (write->get_option("--grm-cutoff")->count() > 0) {
            error = cutoff_error(command.grm_.cutoff_);
        }
        if (error.empty() && write->get_option("--grm-adj")->count() > 0) {
            error = adjustment_error(command.grm_.adjustment_factor_);
        }
        if (error.empty() && write->get_option("--dc")->count() > 0 && command.grm_.sex_file_.empty()) {
            error = "--dc requires the sex information of the individuals: pass --update-sex <file>";
        }
    } else if (used == merge) {
        command.action_ = GrmAction::Merge;
    } else if (used == align) {
        command.action_ = GrmAction::Align;
    } else if (used == prune_big_k) {
        command.action_ = GrmAction::PruneBigK;
        command.has_big_k_value_ = prune_big_k->get_option("--set-value")->count() > 0;
        command.use_v2_module_ = command.big_k_sparse_ || command.has_big_k_value_;
        error = big_k_threshold_error(command.big_k_threshold_);
        if (error.empty() && command.has_big_k_value_) {
            error = finite_option_error("--set-value", command.big_k_value_);
        }
        if (error.empty() && command.use_v2_module_ && !command.grm_.input_binary_) {
            error = "--sparse and --set-value require --input-format binary";
        }
        if (error.empty() && command.big_k_sparse_ && prune_big_k->get_option("--output-format")->count() > 0) {
            error = "--sparse writes .grm.sp and cannot be combined with --output-format";
        }
        if (error.empty() && command.use_v2_module_ && !command.output_binary_) {
            error = "--output-format gz is not supported with --sparse or --set-value";
        }
    } else if (used == pca) {
        command.action_ = GrmAction::Pca;
        if (pca->get_option("pcs")->count() > 0 && command.pc_count_ < 1) {
            error = "pcs must be an integer >= 1";
        } else if (command.grm_.multi_grm_ && pca->get_option("--grm-cutoff")->count() > 0) {
            error = "--grm-cutoff cannot be used in combination with --mgrm";
        } else if (pca->get_option("--grm-cutoff")->count() > 0) {
            error = cutoff_error(command.grm_.cutoff_);
        }
        if (error.empty() && pca->get_option("--gpu-id")->count() > 0 && command.device_ != "cuda") {
            error = "--gpu-id requires --device cuda";
        }
    } else if (used == cutoff) {
        command.action_ = GrmAction::Cutoff;
        error = cutoff_error(command.grm_.cutoff_);
    } else if (used == singleton) {
        command.action_ = GrmAction::Singleton;
        error = cutoff_error(command.grm_.cutoff_);
    } else if (used == unify) {
        command.action_ = GrmAction::Unify;
    } else if (used == subtract) {
        command.action_ = GrmAction::Subtract;
    }
    if (error.empty() &&
        (used == cutoff || used == singleton || (used == prune_big_k && command.use_v2_module_)) &&
        command.grm_.grm_file_ == command.runtime_.out_) {
        error = "it is not allowed to have the same file name for the input and the output files.";
    }
    if (!error.empty()) {
        result.exit_code_ = 2;
        result.error_message_ = error;
        return result;
    }

    if (used == build && command.use_v2_module_ && build->get_option("--part")->count() > 0) {
        command.runtime_.out_ = partition_output_prefix(command.runtime_.out_, command.num_parts_, command.part_);
    }
    result.should_run_ = true;
    return result;
}

} // namespace cli

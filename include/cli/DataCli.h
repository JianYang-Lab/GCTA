#pragma once

#include "cli/NextOptions.h"
#include "cli/RemlOptions.h"

#include <string>

namespace cli {

enum class DataAction {
    MakeBed,
    Frequency,
    FrequencyV1,
    FrequencyX,
    Recode,
    RecodeTransposed,
    SumGenoX,
    RawIllumina,
    TestCovar,
};

enum class DataRecodeMethod {
    Raw,
    Nomiss,
    Std,
};

struct DataRegionOptions {
    std::string extract_snp_;
    std::string exclude_snp_;
    std::string extract_region_snp_;
    std::string exclude_region_snp_;
    int extract_region_snp_kb_ = 0;
    int exclude_region_snp_kb_ = 0;
    int extract_region_chr_ = 0;
    int extract_region_bp_ = 0;
    int extract_region_kb_ = 0;
    int exclude_region_chr_ = 0;
    int exclude_region_bp_ = 0;
    int exclude_region_kb_ = 0;
};

// Standalone covariate diagnostic slice of `data test-covar`; independent of
// the genotype/phenotype slices. The fields mirror Covar::Options one for one.
struct DataTestCovarOptions {
    std::string template_file_; // positional template of sample IDs
    std::string qcovar_file_;   // --qcovar
    std::string covar_file_;    // --covar
    std::string rcovar_file_;   // --rcovar
    std::string envir_file_;    // --envir
    int max_level_ = 33;        // --covar-maxlevel
};

// Typed configuration of one `data` run. The genotype-driven actions share
// the input/dosage/pheno slices; `raw-illumina` carries its raw-Illumina
// pair and `test-covar` runs the standalone Covar diagnostic slice
// (DataTestCovarOptions) without any genotype or phenotype input.
struct DataCommand {
    RuntimeOptions runtime_;
    GenotypeInputOptions input_;
    DosageInputOptions dosage_;
    PhenoCovarOptions pheno_;
    DataAction action_ = DataAction::MakeBed;
    DataRecodeMethod recode_method_ = DataRecodeMethod::Raw;
    DataRegionOptions region_;
    double geno_rate_ = 1.0;
    // Genotype calling and QC of the raw --dosage-call/--hard-call-thresh/
    // --info/--dc flags; the v2 genotype loop consumes them for BGEN reading
    // and the transposed recode.
    bool dosage_call_ = false;      // --dosage-call
    double hard_call_thresh_ = 0.9; // --hard-call-thresh
    double info_score_ = 0.0;       // --info
    int dos_dc_ = -1;               // --dc (-1 equal variance, 0 none, 1 full)
    double gencall_ = 0.7;
    std::string raw_file_list_;
    std::string raw_summary_file_;
    DataTestCovarOptions test_covar_;
};

struct DataParseResult {
    bool should_run_ = false;
    int exit_code_ = 0;
    DataCommand command_;
    std::string help_text_;
    std::string error_message_;
};

// Parses argv beginning with the "data" family word. The result is typed and
// pure: help and usage errors do not touch the logger, threads or data files.
DataParseResult parse_data_command(int argc, char* argv[]);

int run_next_data(int argc, char* argv[]);

} // namespace cli

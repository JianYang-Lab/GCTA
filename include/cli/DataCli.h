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

struct DataCommand {
    RuntimeOptions runtime_;
    GenotypeInputOptions input_;
    DosageInputOptions dosage_;
    PhenoCovarOptions pheno_;
    DataAction action_ = DataAction::MakeBed;
    DataRecodeMethod recode_method_ = DataRecodeMethod::Raw;
    DataRegionOptions region_;
    double geno_rate_ = 1.0;
    double gencall_ = 0.7;
    std::string raw_file_list_;
    std::string raw_summary_file_;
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

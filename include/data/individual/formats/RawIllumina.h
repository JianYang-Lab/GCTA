#pragma once

#include <string>

namespace raw_illumina {
void convert(const std::string& summary_file, const std::string& file_list_file,
             double gen_call_cutoff, const std::string& output_prefix);
}

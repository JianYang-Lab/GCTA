#pragma once

#include <string>

namespace grm_conversion {
void convert(const std::string& grm_file, bool input_binary,
             const std::string& output_prefix, bool output_binary);
}

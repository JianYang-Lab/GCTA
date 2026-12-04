#pragma once

#include <istream>
#include <string>
#include <vector>

namespace id_list {
// Reads whitespace-separated FID/IID pairs and returns "FID:IID" identifiers.
// Only the first pair on each line is read; the rest of the line is ignored.
std::vector<std::string> read_individual_list(std::istream& input);

// Reads non-empty lines as file prefixes. Returns the kept lines in file order.
std::vector<std::string> read_file_prefixes(std::istream& input);
} // namespace id_list

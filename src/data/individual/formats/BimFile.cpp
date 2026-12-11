#include "data/individual/formats/BimFile.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <charconv>
#include <istream>
#include <string>
#include <system_error>

namespace bim_file {
Records read_token_bim(std::istream& input, const std::string& bimfile) {
    Records records;
    std::string chr_token;
    int int_token = 0;
    std::string text_token = "0";
    double double_token = 0.0;
    std::string str_buf;
    while (input >> chr_token) {
        // Keep int_token as the chromosome value so a short row that hits
        // EOF mid-record keeps the legacy position semantics.
        const auto parsed = std::from_chars(chr_token.data(), chr_token.data() + chr_token.size(), int_token);
        if (parsed.ec != std::errc() || parsed.ptr != chr_token.data() + chr_token.size()) {
            LOGGER.e(0, "non-numeric chromosome '" + chr_token + "' at entry " +
                            std::to_string(records.chromosomes_.size() + 1) + " of [" + bimfile +
                            "]: recode X/Y/MT chromosomes to numeric codes (for example 23, 24, 25)");
        }
        records.chromosomes_.push_back(int_token);
        input >> str_buf;
        records.snp_names_.push_back(str_buf);
        input >> double_token;
        records.genetic_distances_.push_back(double_token);
        input >> int_token;
        records.positions_.push_back(int_token);
        input >> text_token;
        to_upper(text_token);
        records.allele1_.push_back(text_token);
        input >> text_token;
        to_upper(text_token);
        records.allele2_.push_back(text_token);
    }
    return records;
}
} // namespace bim_file

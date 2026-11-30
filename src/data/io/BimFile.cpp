#include "data/io/BimFile.h"

#include "infra/utils.hpp"

#include <istream>

namespace BimFile {
    Records readTokenBim(std::istream &input) {
        Records records;
        int ibuf = 0;
        std::string cbuf = "0";
        double dbuf = 0.0;
        std::string str_buf;
        while (input) {
            input >> ibuf;
            if (input.eof()) break;
            records.chromosomes.push_back(ibuf);
            input >> str_buf;
            records.snpNames.push_back(str_buf);
            input >> dbuf;
            records.geneticDistances.push_back(dbuf);
            input >> ibuf;
            records.positions.push_back(ibuf);
            input >> cbuf;
            uppercase_legacy(cbuf);
            records.allele1.push_back(cbuf);
            input >> cbuf;
            uppercase_legacy(cbuf);
            records.allele2.push_back(cbuf);
        }
        return records;
    }
}

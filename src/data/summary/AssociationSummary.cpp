#include "data/summary/AssociationSummary.h"

#include "infra/Logger.h"

#include <cstdlib>
#include <sstream>

AssociationSummary::ParseResult AssociationSummary::parse(
    std::istream &input, const std::map<std::string, int> &genotypeNameMap, bool GC) {
    double f_buf = 0.0, b_buf = 0.0, se_buf = 0.0, p_buf = 0.0, N_buf = 0.0, Vp_buf = 0.0, GC_buf = 0.0, h_buf = 0.0;
    std::string A1_buf, A2_buf;
    std::string snp_buf, str_buf0, str_buf;
    std::map<std::string, int>::const_iterator iter;
    ParseResult result;

    while (input) {
        getline(input, str_buf0);
        std::stringstream iss(str_buf0);
        iss >> snp_buf >> A1_buf >> A2_buf;
        for (char &allele : A1_buf) {
            if (allele >= 'a' && allele <= 'z') allele += 'A' - 'a';
        }
        for (char &allele : A2_buf) {
            if (allele >= 'a' && allele <= 'z') allele += 'A' - 'a';
        }
        iss >> str_buf;
        f_buf = atof(str_buf.c_str());
        iss >> str_buf;
        if (str_buf == "NA" || str_buf == ".") continue;
        b_buf = atof(str_buf.c_str());
        iss >> str_buf;
        if (str_buf == "NA" || str_buf == "." || str_buf == "0") continue;
        se_buf = atof(str_buf.c_str());
        iss >> str_buf;
        if (str_buf == "NA" || str_buf == ".") continue;
        p_buf = atof(str_buf.c_str());
        iss >> str_buf;
        if (str_buf == "NA" || str_buf == ".") continue;
        N_buf = atof(str_buf.c_str());
        if (N_buf < 10) LOGGER.e(0, "invalid sample size in line:\n\"" + str_buf0 + "\"");
        if (input.eof()) break;
        iter = genotypeNameMap.find(snp_buf);
        h_buf = 2.0 * f_buf * (1.0 - f_buf);
        Vp_buf = h_buf * N_buf * se_buf * se_buf + h_buf * b_buf * b_buf * N_buf / (N_buf - 1.0);
        if (Vp_buf < 0.0) LOGGER.e(0, "in line:\n\"" + str_buf0 + "\"");
        result.Vp.push_back(Vp_buf);
        if (GC) {
            GC_buf = b_buf * b_buf / se_buf / se_buf;
            if (GC_buf < 0) LOGGER.e(0, "in line:\n\"" + str_buf0 + "\"");
            result.GC.push_back(GC_buf);
        }
        result.count++;
        if (iter == genotypeNameMap.end()) continue;
        result.rows.push_back(Row{snp_buf, A1_buf, A2_buf, f_buf, b_buf, se_buf, p_buf, N_buf});
    }
    return result;
}

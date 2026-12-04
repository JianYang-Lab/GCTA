#include "analysis/reml/REMLInput.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <ios>
#include <optional>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

reml_input::Phenotypes reml_input::read_phenotypes(
    const std::string& filename, int selected_trait,
    std::optional<int> second_trait) {
    // Read phenotype data
    std::ifstream in_phen(filename.c_str());
    if (!in_phen) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");

    Phenotypes phenotypes;
    std::vector<std::string> fields;
    std::string str_buf, fid_buf, pid_buf;
    LOGGER << "Reading phenotypes from [" + filename + "]." << std::endl;
    std::getline(in_phen, str_buf);
    int phen_num = split_fields(str_buf, fields) - 2;
    if (phen_num <= 0) LOGGER.e(0, "no phenotype data is found.");
    if (phen_num > 1) {
        LOGGER << "There are " << phen_num << " traits specified in the file ["
               << filename << "]." << std::endl;
    }
    if (selected_trait > phen_num) {
        std::stringstream errmsg;
        errmsg << "can not find the " << selected_trait << "th trait in the file ["
               << filename << "].";
        LOGGER.e(0, errmsg.str());
    }
    if (second_trait && *second_trait > phen_num) {
        std::stringstream errmsg;
        errmsg << "can not find the " << *second_trait << "th trait in the file ["
               << filename << "].";
        LOGGER.e(0, errmsg.str());
    }
    if (second_trait) {
        LOGGER << "Traits " << selected_trait << " and " << *second_trait
               << " are included in the bivariate analysis." << std::endl;
    } else {
        if (phen_num > 1) {
            LOGGER << "Trait #" << selected_trait << " is included for analysis."
                   << std::endl;
        }
    }
    in_phen.seekg(std::ios::beg);
    const int mphen = selected_trait - 1;
    const int mphen2 = second_trait ? *second_trait - 1 : 0;
    int line = 1;
    while (in_phen) {
        line++;
        in_phen >> fid_buf;
        if (in_phen.eof()) break;
        in_phen >> pid_buf;
        std::getline(in_phen, str_buf);
        if (split_fields(str_buf, fields) != phen_num) {
            std::stringstream errmsg;
            errmsg << fields.size() - phen_num
                   << " phenotype values are missing in line #" << line
                   << " in the file [" << filename << "]";
            LOGGER.e(0, errmsg.str());
        }
        if (second_trait) {
            if ((fields[mphen] == "-9" || fields[mphen] == "NA") && (fields[mphen2] == "-9" || fields[mphen2] == "NA")) {
                continue;
            }
        } else {
            if (fields[mphen] == "-9" || fields[mphen] == "NA") continue;
        }
        phenotypes.rows_.ids_.push_back(fid_buf + ":" + pid_buf);
        phenotypes.family_ids_.push_back(fid_buf);
        phenotypes.individual_ids_.push_back(pid_buf);
        phenotypes.rows_.values_.push_back(fields);
    }
    in_phen.close();
    phenotypes.rows_.column_count_ = phen_num;
    LOGGER << "Non-missing phenotypes of " << phenotypes.rows_.values_.size()
           << " individuals are included from [" << filename << "]." << std::endl;
    return phenotypes;
}

int reml_input::read_factor(std::ifstream& stream, Rows& rows) {
    int line = 0, fac_num = 0, prev_fac_num = 0;
    std::string str_buf, id_buf;
    std::vector<std::string> fields;
    while (stream) {
        stream >> str_buf;
        if (stream.eof()) break;
        id_buf = str_buf;
        stream >> str_buf;
        id_buf += ":" + str_buf;
        std::getline(stream, str_buf);
        fac_num = split_fields(str_buf, fields);
        if (line > 0 && fac_num != prev_fac_num) {
            LOGGER.e(0, "each row should have the same number of columns.\n" + id_buf + "\t" + str_buf);
        }
        line++;
        prev_fac_num = fac_num;
        bool continue_flag = false;
        for (int i = 0; i < fac_num; i++) {
            if (fields[i] == "-9" || fields[i] == "NA") continue_flag = true;
        }
        if (continue_flag) continue;
        rows.ids_.push_back(id_buf);
        rows.values_.push_back(fields);
    }
    stream.close();
    rows.column_count_ = fac_num;
    return fac_num;
}

int reml_input::read_covariates(const std::string& filename, Rows& rows,
                                bool quantitative) {
    // Read covariate data
    std::ifstream in_covar(filename.c_str());
    if (!in_covar) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");

    rows.ids_.clear();
    rows.values_.clear();
    rows.column_count_ = 0;
    if (quantitative) {
        LOGGER << "Reading quantitative covariate(s) from [" + filename + "]."
               << std::endl;
    } else {
        LOGGER << "Reading discrete covariate(s) from [" + filename + "]."
               << std::endl;
    }
    const int covar_num = read_factor(in_covar, rows);
    if (quantitative) {
        LOGGER << covar_num << " quantitative covariate(s) of " << rows.ids_.size()
               << " individuals are included from [" + filename + "]." << std::endl;
    } else {
        LOGGER << covar_num << " discrete covariate(s) of " << rows.ids_.size()
               << " individuals are included from [" + filename + "]." << std::endl;
    }

    return covar_num;
}

int reml_input::read_environmental_factors(const std::string& filename, Rows& rows,
                                           bool continuous) {
    // Read phenotype data
    std::ifstream in_ge(filename.c_str());
    if (!in_ge) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");

    rows.ids_.clear();
    rows.values_.clear();
    rows.column_count_ = 0;
    std::string env = "environmental";
    if (continuous == true) env = "continuous " + env;
    else env = "categorical " + env;
    LOGGER << "Reading " << env
           << " factor(s) for the analysis of GE interaction from [" + filename + "]." << std::endl;
    const int ge_num = read_factor(in_ge, rows);
    if (ge_num == 0) {
        LOGGER.e(0, "no " + env + " factor is specified. Please check the format of the file: " + filename + ".");
    }
    LOGGER << ge_num << " " << env << " factor(s) for " << rows.ids_.size()
           << " individuals are included from [" + filename + "]." << std::endl;

    return ge_num;
}

reml_input::Weights reml_input::read_weights(const std::string& filename) {
    // Read weight data
    std::ifstream in_phen(filename.c_str());
    if (!in_phen) LOGGER.e(0, "cannot open the weight [" + filename + "] to read.");

    Weights weights;
    std::string str_buf, fid_buf, pid_buf;
    std::vector<std::string> fields;
    LOGGER << "Reading weights from [" + filename + "]." << std::endl;
    std::getline(in_phen, str_buf);
    int phen_num = split_fields(str_buf, fields) - 2;
    if (phen_num <= 0) LOGGER.e(0, "no weight data is found.");
    if (phen_num > 1) {
        LOGGER << "There are " << phen_num << " weights specified in the file ["
               << filename << "], however, only the first one is used." << std::endl;
    }
    in_phen.seekg(std::ios::beg);
    int line = 1;
    while (in_phen) {
        line++;
        in_phen >> fid_buf;
        if (in_phen.eof()) break;
        in_phen >> pid_buf;
        std::getline(in_phen, str_buf);
        if (split_fields(str_buf, fields) != phen_num) {
            std::stringstream errmsg;
            errmsg << fields.size() - phen_num
                   << " weight values are missing in line #" << line
                   << " in the file [" << filename << "]";
            LOGGER.e(0, errmsg.str());
        }

        const char* text_token = fields[0].c_str();
        char* p_end;
        double value_token = strtod(text_token, &p_end);
        if (std::isfinite(value_token) && strlen(text_token) == static_cast<std::size_t>(p_end - text_token)) {
            weights.ids_.push_back(fid_buf + ":" + pid_buf);
            weights.values_.push_back(value_token);
        } else {
            LOGGER.w(0, "ignored line #" + std::to_string(line) + ".");
        }
    }
    in_phen.close();
    LOGGER << "Non-missing weights of " << weights.ids_.size()
           << " individuals are included from [" + filename + "]." << std::endl;
    return weights;
}

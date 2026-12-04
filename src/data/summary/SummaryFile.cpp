#include "data/summary/SummaryFile.h"

#include "analysis/stat/StatLib.h"

#include "infra/Logger.h"
#include "infra/string_utils.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <istream>
#include <iterator>
#include <map>
#include <ostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

template <typename Scalar>
void assign_summary_value(const std::string& token, Scalar& destination, bool& missing) {
    if (token != "." && token != "NA" && token != "NAN") {
        destination = static_cast<Scalar>(atof(token.c_str()));
    } else {
        destination = static_cast<Scalar>(std::nan(""));
        missing = true;
    }
}

} // namespace

void summary_file::init_meta_snp_map(const std::vector<std::string>& snp_list,
                                     std::map<std::string, int>& snp_name_map,
                                     std::vector<std::string>& snp_name,
                                     std::vector<int>& remain_snp) {
    snp_name_map.clear();
    remain_snp.resize(snp_list.size());
    for (std::size_t i = 0; i < snp_list.size(); i++) {
        const std::size_t previous_size = snp_name_map.size();
        snp_name_map.insert(std::pair<std::string, int>(snp_list[i], static_cast<int>(i)));
        if (snp_name_map.size() == previous_size) {
            LOGGER.e(0, "Duplicated SNP ID found: " + snp_list[i] + ".");
        }
        remain_snp[i] = static_cast<int>(i);
    }
    snp_name = snp_list;
}

void summary_file::update_meta_snp(std::map<std::string, int>& snp_name_map,
                                   std::vector<std::string>& snp_name,
                                   std::vector<int>& snp_remain) {
    const std::vector<std::string> old_names = snp_name;
    const std::vector<int> old_remain = snp_remain;
    const std::size_t snp_count = old_remain.size();

    snp_name.clear();
    snp_name.resize(snp_count);
    snp_remain.clear();
    snp_remain.resize(snp_count);
    for (std::size_t i = 0; i < snp_count; i++) {
        snp_name[i] = old_names[old_remain[i]];
        snp_remain[i] = static_cast<int>(i);
    }

    snp_name_map.clear();
    for (std::size_t i = 0; i < snp_count; i++) {
        snp_name_map.insert(std::pair<std::string, int>(snp_name[i], static_cast<int>(i)));
    }
}

void summary_file::update_mtcojo_snp_rm(const std::vector<std::string>& adjusted_snps,
                                        std::map<std::string, int>& snp_id_map,
                                        std::vector<int>& remain_snp_indx) {
    for (const std::string& snp : adjusted_snps) {
        snp_id_map.erase(snp);
    }

    remain_snp_indx.clear();
    remain_snp_indx.resize(snp_id_map.size());
    std::size_t i = 0;
    for (const auto& entry : snp_id_map) {
        remain_snp_indx[i++] = entry.second;
    }
    std::stable_sort(remain_snp_indx.begin(), remain_snp_indx.end());
}

std::vector<std::string> summary_file::read_snp_list_txt(std::istream& input,
                                                         const std::string& filename,
                                                         std::map<std::string, int>& snp_name_map,
                                                         double threshold) {
    std::string line;
    std::vector<std::string> snp_list;
    int line_number = 0;

    while (std::getline(input, line)) {
        line_number++;
        std::istringstream line_stream(line);
        std::istream_iterator<std::string> begin(line_stream), end;
        std::vector<std::string> fields(begin, end);
        if (fields.size() != 8) {
            LOGGER.e(0, "the GWAS summary data file [" + filename + "] should be in GCTA-COJO format, line " + std::to_string(line_number) + ".");
        }
        if (line_number == 1) continue;
        snp_list.push_back(fields[0]);
        std::string value = fields[6];
        double p_value = 1.0;
        if (value != "." && value != "NA" && value != "NAN") p_value = atof(value.c_str());
        if (p_value < threshold && snp_name_map.find(fields[0]) == snp_name_map.end()) {
            int size = snp_name_map.size();
            snp_name_map.insert(std::pair<std::string, int>(fields[0], size));
        }
    }
    return snp_list;
}

std::vector<std::string> summary_file::read_snp_list_gz(std::istream& input,
                                                        const std::string& filename,
                                                        std::map<std::string, int>& snp_name_map,
                                                        double threshold) {
    std::string token, value;
    std::vector<std::string> snp_list;
    int line_number = 0;
    const int max_line_length = 1024;
    char line_buffer[max_line_length];

    const std::string error_message = "Failed to read [" + filename + "]. An error occurs in line ";

    while (1) {
        input.getline(line_buffer, max_line_length, '\n');
        if (input.fail() || !input.good()) break;
        line_number++;
        if (line_number == 1) continue;
        std::stringstream row(line_buffer);
        if (!(row >> token)) LOGGER.e(0, error_message + std::to_string(line_number) + "," + line_buffer);
        snp_list.push_back(token);
        for (int i = 0; i < 6; i++)
            if (!(row >> value)) LOGGER.e(0, error_message + std::to_string(line_number) + "," + line_buffer);
        double p_value = 1.0;
        if (value != "." && value != "NA" && value != "NAN") p_value = atof(value.c_str());
        if (p_value < threshold && snp_name_map.find(token) == snp_name_map.end()) {
            int size = snp_name_map.size();
            snp_name_map.insert(std::pair<std::string, int>(token, size));
        }
    }
    return snp_list;
}

template <typename Scalar>
std::vector<std::string> summary_file::remove_freq_diff_snps(
    const std::vector<std::string>& meta_snp_name,
    const std::vector<int>& meta_snp_remain,
    const std::map<std::string, int>& snp_name_map,
    const std::vector<double>& ref_freq,
    const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& meta_freq,
    const std::vector<std::vector<bool>>& snp_flag,
    int ntrait, double freq_thresh, const std::string& outfile_name) {
    std::vector<std::string> af_snps;

    for (int snp_index : meta_snp_remain) {
        const std::string& snp_name = meta_snp_name[snp_index];
        std::vector<double> snp_freq;

        const auto ref_iter = snp_name_map.find(snp_name);
        if (ref_iter != snp_name_map.end()) {
            snp_freq.push_back(ref_freq[ref_iter->second] / 2.0);
        }

        for (int j = 0; j < ntrait; j++) {
            if (!snp_flag[j][snp_index]) continue;
            const Scalar value = meta_freq(snp_index, j);
            if (std::isnan(value)) continue;
            snp_freq.push_back(value);
        }

        double max_freq_dev = 0.0;
        for (std::size_t t1 = 0; t1 + 1 < snp_freq.size(); t1++) {
            for (std::size_t t2 = t1 + 1; t2 < snp_freq.size(); t2++) {
                const double freq_dev = std::fabs(snp_freq[t1] - snp_freq[t2]);
                if (max_freq_dev < freq_dev) max_freq_dev = freq_dev;
            }
        }
        if (max_freq_dev > freq_thresh) af_snps.push_back(snp_name);
    }

    if (!af_snps.empty()) {
        const std::string af_snp_file = outfile_name + ".freq.badsnps";
        std::ofstream output(af_snp_file.c_str());
        if (!output) LOGGER.e(0, "cannot open file [" + af_snp_file + "] to write bad SNPs.");
        for (const std::string& snp : af_snps) output << snp << std::endl;
        output.close();
        LOGGER.i(0, std::to_string(af_snps.size()) +
                        " SNP(s) have large difference of allele frequency between the GWAS summary data and the reference sample. These SNPs have been saved in [" +
                        af_snp_file + "].");
        if (af_snps.size() > meta_snp_remain.size() * 0.05) {
            LOGGER.e(0, "there are too many SNPs that have large difference in allele frequency. Please check the GWAS summary data.");
        }
    }

    return af_snps;
}

template <typename Scalar>
std::vector<std::string> summary_file::remove_bad_snps(
    const std::vector<std::string>& snp_name,
    const std::vector<int>& snp_remain,
    const std::vector<std::vector<bool>>& snp_flag,
    std::vector<std::vector<std::string>>& snp_a1,
    std::vector<std::vector<std::string>>& snp_a2,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& snp_freq,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& snp_b,
    const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& snp_se,
    const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& snp_pval,
    const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& snp_n,
    const std::map<std::string, int>& plink_snp_name_map,
    const std::vector<std::string>& snp_ref_a1,
    const std::vector<std::string>& snp_ref_a2,
    int ntarget, int ncovar, const std::string& outfile_name) {
    const double min_se = 1e-6;
    const int nsnp = snp_remain.size();
    const int npheno = ntarget + ncovar;
    double snp_freq_bak = 0.0;
    std::string snp_a1_bak = "", snp_a2_bak = "";
    std::vector<std::string> bad_snps;

    for (int i = 0; i < nsnp; i++) {
        bool iter_flag = true;
        int snp_indx = -9;
        std::vector<std::string> allele_buf;
        const auto iter = plink_snp_name_map.find(snp_name[snp_remain[i]]);
        if (iter != plink_snp_name_map.end()) snp_indx = iter->second;
        if (snp_indx > 0) {
            allele_buf.push_back(snp_ref_a1[snp_indx]);
            allele_buf.push_back(snp_ref_a2[snp_indx]);
        } else {
            for (int j = 0; j < npheno; j++) {
                if (snp_flag[j][snp_remain[i]]) {
                    allele_buf.push_back(snp_a1[j][snp_remain[i]]);
                    allele_buf.push_back(snp_a2[j][snp_remain[i]]);
                    break;
                }
            }
        }

        snp_a1_bak = allele_buf[0];
        snp_a2_bak = allele_buf[1];
        for (int j = 0; j < npheno; j++) {
            if (!snp_flag[j][snp_remain[i]]) continue;
            allele_buf.push_back(snp_a1[j][snp_remain[i]]);
            allele_buf.push_back(snp_a2[j][snp_remain[i]]);
            if (std::isnan(snp_b(snp_remain[i], j)) || std::isnan(snp_se(snp_remain[i], j)) ||
                std::isnan(snp_pval(snp_remain[i], j)) || std::isnan(snp_n(snp_remain[i], j))) {
                iter_flag = false;
                break;
            }
            if (snp_se(snp_remain[i], j) < min_se) {
                iter_flag = false;
                break;
            }
            if (iter_flag && (allele_buf[0] != snp_a1[j][snp_remain[i]])) {
                snp_b(snp_remain[i], j) = -1 * snp_b(snp_remain[i], j);
                if (!std::isnan(snp_freq(snp_remain[i], j)))
                    snp_freq(snp_remain[i], j) = 1 - snp_freq(snp_remain[i], j);
                std::swap(snp_a1[j][snp_remain[i]], snp_a2[j][snp_remain[i]]);
            }
            snp_freq_bak = snp_freq(snp_remain[i], j);
        }

        std::stable_sort(allele_buf.begin(), allele_buf.end());
        allele_buf.erase(std::unique(allele_buf.begin(), allele_buf.end()), allele_buf.end());
        if (allele_buf.size() != 2) iter_flag = false;
        if (!iter_flag) bad_snps.push_back(snp_name[snp_remain[i]]);

        if (!snp_flag[0][snp_remain[i]]) {
            snp_a1[0][snp_remain[i]] = snp_a1_bak;
            snp_a2[0][snp_remain[i]] = snp_a2_bak;
            snp_freq(snp_remain[i], 0) = snp_freq_bak;
        }
    }

    if (!bad_snps.empty()) {
        const std::string bad_snp_file = outfile_name + ".badsnps";
        std::ofstream output(bad_snp_file.c_str());
        if (!output) LOGGER.e(0, "cannot open file [" + bad_snp_file + "] to write bad SNPs.");
        for (const std::string& snp : bad_snps) output << snp << std::endl;
        output.close();
        LOGGER.i(0, std::to_string(bad_snps.size()) +
                        " SNPs have missing value or mismatched alleles. These SNPs have been saved in [" +
                        bad_snp_file + "].");
    }

    std::stable_sort(bad_snps.begin(), bad_snps.end());
    return bad_snps;
}

template <typename Scalar>
double summary_file::read_single_trait_txt(std::istream& input, const std::string& filename,
                                           const std::map<std::string, int>& id_map,
                                           std::vector<std::string>& snp_a1, std::vector<std::string>& snp_a2,
                                           Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_freq,
                                           Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_b,
                                           Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_se,
                                           Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_pval,
                                           Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_n,
                                           std::vector<bool>& snp_flag) {
    std::string line;
    std::vector<double> variances;
    int line_number = 0;

    while (std::getline(input, line)) {
        line_number++;
        std::istringstream line_stream(line);
        std::istream_iterator<std::string> begin(line_stream), end;
        std::vector<std::string> fields(begin, end);
        if (fields.size() != 8) {
            LOGGER.e(0, "the GWAS summary data file [" + filename + "] should be in GCTA-COJO format, line " + std::to_string(line_number) + ".");
        }
        if (line_number == 1) continue;
        const auto iter = id_map.find(fields[0]);
        if (iter == id_map.end()) continue;

        const int index = iter->second;
        snp_a1[index] = fields[1];
        snp_a2[index] = fields[2];
        to_upper(snp_a1[index]);
        to_upper(snp_a2[index]);

        bool missing = false;
        assign_summary_value(fields[3], snp_freq(index), missing);
        assign_summary_value(fields[4], snp_b(index), missing);
        assign_summary_value(fields[5], snp_se(index), missing);
        assign_summary_value(fields[6], snp_pval(index), missing);
        assign_summary_value(fields[7], snp_n(index), missing);
        snp_flag[index] = true;

        if (!missing) {
            const Scalar h_value = 2 * snp_freq(index) * (1 - snp_freq(index));
            const auto heterozygosity = static_cast<double>(h_value);
            const auto beta = static_cast<double>(snp_b(index));
            const auto se = static_cast<double>(snp_se(index));
            const auto sample_size = static_cast<double>(snp_n(index));
            variances.push_back(heterozygosity * beta * beta + heterozygosity * sample_size * se * se);
        }
    }

    return variances.empty() ? 0.0 : stat_lib::median(variances);
}

template <typename Scalar>
double summary_file::read_single_trait_gz(std::istream& input, const std::string& filename,
                                          const std::map<std::string, int>& id_map,
                                          std::vector<std::string>& snp_a1, std::vector<std::string>& snp_a2,
                                          Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_freq,
                                          Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_b,
                                          Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_se,
                                          Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_pval,
                                          Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& snp_n,
                                          std::vector<bool>& snp_flag) {
    const int max_line_length = 1024;
    char line_buffer[max_line_length];
    std::vector<double> variances;
    int line_number = 0;

    const std::string error_message = "Failed to read [" + filename + "]. An error occurs in line ";

    while (1) {
        input.getline(line_buffer, max_line_length, '\n');
        if (input.fail() || !input.good()) break;
        line_number++;
        if (line_number == 1) continue;

        std::istringstream row(line_buffer);
        std::string snp_name, a1, a2;
        if (!(row >> snp_name)) LOGGER.e(0, error_message + std::to_string(line_number) + "," + line_buffer);
        const auto iter = id_map.find(snp_name);
        if (iter == id_map.end()) continue;

        const int index = iter->second;
        if (!(row >> a1)) LOGGER.e(0, error_message + std::to_string(line_number) + "," + line_buffer);
        to_upper(a1);
        snp_a1[index] = a1;
        if (!(row >> a2)) LOGGER.e(0, error_message + std::to_string(line_number) + "," + line_buffer);
        to_upper(a2);
        snp_a2[index] = a2;

        bool missing = false;
        std::string value;
        if (!(row >> value)) LOGGER.e(0, error_message + std::to_string(line_number) + "," + line_buffer);
        assign_summary_value(value, snp_freq(index), missing);
        if (!(row >> value)) LOGGER.e(0, error_message + std::to_string(line_number) + "," + line_buffer);
        assign_summary_value(value, snp_b(index), missing);
        if (!(row >> value)) LOGGER.e(0, error_message + std::to_string(line_number) + "," + line_buffer);
        assign_summary_value(value, snp_se(index), missing);
        if (!(row >> value)) LOGGER.e(0, error_message + std::to_string(line_number) + "," + line_buffer);
        assign_summary_value(value, snp_pval(index), missing);
        if (!(row >> value)) LOGGER.e(0, error_message + std::to_string(line_number) + "," + line_buffer);
        assign_summary_value(value, snp_n(index), missing);
        snp_flag[index] = true;

        if (!missing) {
            const Scalar h_value = 2 * snp_freq(index) * (1 - snp_freq(index));
            const auto heterozygosity = static_cast<double>(h_value);
            const auto beta = static_cast<double>(snp_b(index));
            const auto se = static_cast<double>(snp_se(index));
            const auto sample_size = static_cast<double>(snp_n(index));
            variances.push_back(heterozygosity * beta * beta + heterozygosity * sample_size * se * se);
        }
    }

    return variances.empty() ? 0.0 : stat_lib::median(variances);
}

template std::vector<std::string> summary_file::remove_freq_diff_snps<double>(
    const std::vector<std::string>&, const std::vector<int>&,
    const std::map<std::string, int>&, const std::vector<double>&,
    const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>&,
    const std::vector<std::vector<bool>>&, int, double, const std::string&);
template std::vector<std::string> summary_file::remove_freq_diff_snps<float>(
    const std::vector<std::string>&, const std::vector<int>&,
    const std::map<std::string, int>&, const std::vector<double>&,
    const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>&,
    const std::vector<std::vector<bool>>&, int, double, const std::string&);
template std::vector<std::string> summary_file::remove_bad_snps<double>(
    const std::vector<std::string>&, const std::vector<int>&,
    const std::vector<std::vector<bool>>&, std::vector<std::vector<std::string>>&,
    std::vector<std::vector<std::string>>&,
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>&,
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>&,
    const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>&,
    const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>&,
    const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>&,
    const std::map<std::string, int>&, const std::vector<std::string>&,
    const std::vector<std::string>&, int, int, const std::string&);
template std::vector<std::string> summary_file::remove_bad_snps<float>(
    const std::vector<std::string>&, const std::vector<int>&,
    const std::vector<std::vector<bool>>&, std::vector<std::vector<std::string>>&,
    std::vector<std::vector<std::string>>&,
    Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>&,
    Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>&,
    const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>&,
    const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>&,
    const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>&,
    const std::map<std::string, int>&, const std::vector<std::string>&,
    const std::vector<std::string>&, int, int, const std::string&);

template double summary_file::read_single_trait_txt<double>(
    std::istream&, const std::string&, const std::map<std::string, int>&,
    std::vector<std::string>&, std::vector<std::string>&,
    Eigen::Matrix<double, Eigen::Dynamic, 1>&, Eigen::Matrix<double, Eigen::Dynamic, 1>&,
    Eigen::Matrix<double, Eigen::Dynamic, 1>&, Eigen::Matrix<double, Eigen::Dynamic, 1>&,
    Eigen::Matrix<double, Eigen::Dynamic, 1>&, std::vector<bool>&);
template double summary_file::read_single_trait_txt<float>(
    std::istream&, const std::string&, const std::map<std::string, int>&,
    std::vector<std::string>&, std::vector<std::string>&,
    Eigen::Matrix<float, Eigen::Dynamic, 1>&, Eigen::Matrix<float, Eigen::Dynamic, 1>&,
    Eigen::Matrix<float, Eigen::Dynamic, 1>&, Eigen::Matrix<float, Eigen::Dynamic, 1>&,
    Eigen::Matrix<float, Eigen::Dynamic, 1>&, std::vector<bool>&);
template double summary_file::read_single_trait_gz<double>(
    std::istream&, const std::string&, const std::map<std::string, int>&,
    std::vector<std::string>&, std::vector<std::string>&,
    Eigen::Matrix<double, Eigen::Dynamic, 1>&, Eigen::Matrix<double, Eigen::Dynamic, 1>&,
    Eigen::Matrix<double, Eigen::Dynamic, 1>&, Eigen::Matrix<double, Eigen::Dynamic, 1>&,
    Eigen::Matrix<double, Eigen::Dynamic, 1>&, std::vector<bool>&);
template double summary_file::read_single_trait_gz<float>(
    std::istream&, const std::string&, const std::map<std::string, int>&,
    std::vector<std::string>&, std::vector<std::string>&,
    Eigen::Matrix<float, Eigen::Dynamic, 1>&, Eigen::Matrix<float, Eigen::Dynamic, 1>&,
    Eigen::Matrix<float, Eigen::Dynamic, 1>&, Eigen::Matrix<float, Eigen::Dynamic, 1>&,
    Eigen::Matrix<float, Eigen::Dynamic, 1>&, std::vector<bool>&);

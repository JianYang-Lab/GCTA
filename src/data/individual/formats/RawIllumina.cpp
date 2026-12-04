#include "data/individual/formats/RawIllumina.h"

#include "infra/Logger.h"

#include <cstdlib>
#include <fstream>
#include <ostream>
#include <string>
#include <vector>

namespace {

int split_fields(const std::string& text, std::vector<std::string>& fields,
                 const std::string& separator = "\t ,;\n") {
    if (text.empty()) return 0;
    fields.clear();

    bool looking = false;
    std::string field;
    std::string symbol_pool = "`1234567890-=~!@#$%^&*()_+qwertyuiop[]\\asdfghjkl;'zxcvbnm,./QWERTYUIOP{}|ASDFGHJKL:\"ZXCVBNM<>? \t\n";
    for (char value : separator) {
        const auto position = symbol_pool.find(value);
        if (position != std::string::npos) symbol_pool.erase(symbol_pool.begin() + position);
    }

    for (char value : text) {
        if (symbol_pool.find(value) != std::string::npos) {
            if (!looking) looking = true;
            field += value;
        } else if (looking) {
            looking = false;
            fields.push_back(field);
            field.clear();
        }
    }
    if (looking) fields.push_back(field);
    return fields.size();
}

void write_sample(std::ofstream& ped, const std::string& filename, double cutoff,
                  const std::vector<std::string>& snp_names) {
    std::ifstream input(filename);
    if (!input) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");

    std::string line;
    std::vector<std::string> fields;
    for (int i = 0; i < 2; i++) std::getline(input, line);
    split_fields(line, fields);
    const bool old_version = fields[2] == "1.1.9";
    for (int i = 0; i < 3; i++) std::getline(input, line);
    split_fields(line, fields);
    const int snp_count = std::atoi(fields[2].c_str());
    if (snp_count != static_cast<int>(snp_names.size())) {
        LOGGER.e(0, "the number of SNPs specified in the summary data file does not match that in the raw genotype file [" + filename + "].");
    }
    for (int i = 0; i < 6; i++) std::getline(input, line);

    for (int i = 0; i < snp_count; i++) {
        std::getline(input, line);
        split_fields(line, fields);
        if (fields[0] != snp_names[i]) {
            LOGGER.e(0, "the SNP [" + fields[0] + "] specified in the summary data file does not match that in the raw genotype file [" + filename + "]. Has the order of the SNPs been changed?");
        }
        const std::string iid = fields[1];
        const std::string fid = old_version ? iid : fields[2];
        char a1;
        char a2;
        double gen_call;
        if (old_version) {
            a1 = fields[2][0];
            a2 = fields[3][0];
            gen_call = std::atof(fields[8].c_str());
        } else {
            gen_call = std::atof(fields[3].c_str());
            a1 = fields[6][0];
            a2 = fields[7][0];
        }
        if (gen_call < cutoff) a1 = a2 = '0';
        if (i == 0) ped << fid << " " << iid << " -9 -9 -9 -9 ";
        ped << a1 << " " << a2 << " ";
    }
    ped << std::endl;
}

} // namespace

void raw_illumina::convert(const std::string& summary_file, const std::string& file_list_file,
                           double gen_call_cutoff, const std::string& output_prefix) {
    LOGGER << "Reading summary information of the SNPs ..." << std::endl;
    std::ifstream summary(summary_file);
    if (!summary) LOGGER.e(0, "cannot open the file [" + summary_file + "] to read.");

    std::vector<std::string> snp_names;
    std::vector<int> chromosomes;
    std::vector<int> positions;
    std::string line;
    std::vector<std::string> fields;
    std::getline(summary, line);
    while (std::getline(summary, line)) {
        split_fields(line, fields);
        int field = 0;
        snp_names.push_back(fields[++field]);
        chromosomes.push_back(std::atoi(fields[++field].c_str()));
        positions.push_back(std::atoi(fields[++field].c_str()));
    }
    const int snp_count = snp_names.size();
    LOGGER << snp_count << " SNPs specified in [" + summary_file + "]." << std::endl;

    const std::string map_file = output_prefix + ".map";
    std::ofstream map(map_file);
    LOGGER << "Saving PLINK MAP file ..." << std::endl;
    if (!map) LOGGER.e(0, "cannot open the file [" + map_file + "] to write.");
    for (int i = 0; i < snp_count; i++) {
        map << chromosomes[i] << "\t" << snp_names[i] << "\t0\t" << positions[i] << std::endl;
    }
    map.close();
    LOGGER << "PLINK MAP file has been saved in [" + map_file + "].\n"
           << std::endl;

    std::ifstream file_list(file_list_file);
    if (!file_list) LOGGER.e(0, "cannot open the file [" + file_list_file + "] to read.");
    std::vector<std::string> filenames;
    while (std::getline(file_list, line)) {
        if (split_fields(line, fields) == 1) filenames.push_back(fields[0]);
    }
    const int sample_count = filenames.size();
    LOGGER << sample_count << " raw genotype data filenames specified in [" + file_list_file + "]." << std::endl;

    LOGGER << "Reading the raw genotype files and saving the genotype data in PLINK PED format ..." << std::endl;
    LOGGER << "(SNP genotypes with GenCall rate < " << gen_call_cutoff << " are regarded as missing)" << std::endl;
    const std::string ped_file = output_prefix + ".ped";
    std::ofstream ped(ped_file);
    if (!ped) LOGGER.e(0, "cannot open the file [" + ped_file + "] to read.");
    for (int i = 0; i < sample_count; i++) {
        write_sample(ped, filenames[i], gen_call_cutoff, snp_names);
        LOGGER << i + 1 << " of " << sample_count << " files.\r";
    }
    LOGGER << "Genotype data for " << sample_count << " individuals have been save in the file [" + ped_file + "]." << std::endl;
    ped.close();
}

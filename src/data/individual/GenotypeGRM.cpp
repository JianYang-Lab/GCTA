#include "analysis/grm/DenseGRM.h"
#include "analysis/grm/GRMMerge.h"

#include "data/individual/GenotypeData.h"

#include "infra/Logger.h"

#include <fstream>
#include <ostream>
#include <string>
#include <vector>

void GenotypeData::enable_grm_bin_flag() {
    grm_bin_flag_ = true;
}

int GenotypeData::read_grm_id(std::string grm_file, std::vector<std::string>& grm_id, bool out_id_log, bool read_id_only) {
    // read GRM IDs
    std::string grm_id_file = grm_file + ".grm.id";
    if (out_id_log) LOGGER << "Reading IDs of the GRM from [" + grm_id_file + "]." << std::endl;
    std::ifstream i_grm_id(grm_id_file.c_str());
    if (!i_grm_id) LOGGER.e(0, "cannot open the file [" + grm_id_file + "] to read.");
    std::string str_buf, id_buf;
    std::vector<std::string> fid, pid;
    grm_id.clear();
    while (i_grm_id) {
        i_grm_id >> str_buf;
        if (i_grm_id.eof()) break;
        fid.push_back(str_buf);
        id_buf = str_buf + ":";
        i_grm_id >> str_buf;
        pid.push_back(str_buf);
        id_buf += str_buf;
        grm_id.push_back(id_buf);
        std::getline(i_grm_id, str_buf);
    }
    i_grm_id.close();
    int num_indi = grm_id.size();
    if (out_id_log) LOGGER << num_indi << " IDs are read from [" + grm_id_file + "]." << std::endl;

    if (id_map_.empty()) {
        fid_ = fid;
        pid_ = pid;
        indi_num_ = fid_.size();
        sex_.resize(fid_.size());
        init_keep();
    }

    return (num_indi);
}

void GenotypeData::read_grm(std::string grm_file, std::vector<std::string>& grm_id, bool out_id_log, bool read_id_only, bool dont_read_n) {
    const int num_indi = read_grm_id(grm_file, grm_id, out_id_log, read_id_only);
    if (read_id_only) return;
    dense_grm::MatrixData data = dense_grm::read(grm_file, num_indi, grm_bin_flag_, dont_read_n, within_family_);
    grm_ = data.matrix_;
    if (!dont_read_n) grm_n_ = data.counts_;
}

void GenotypeData::read_grm_filenames(std::string merge_grm_file, std::vector<std::string>& grm_files, bool out_log) {
    grm_files = grm_merge::read_file_list(merge_grm_file, out_log);
}

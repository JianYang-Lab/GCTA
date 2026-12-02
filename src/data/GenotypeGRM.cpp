#include "data/GenotypeData.h"

#include "analysis/GRMManipulation.h"
#include "analysis/GRMMerge.h"

#include "data/io/DenseGRM.h"

#include "infra/Logger.h"

#include <fstream>
#include <string>
#include <vector>

void GenotypeData::enable_grm_bin_flag() {
    _grm_bin_flag = true;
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
    int n = grm_id.size();
    if (out_id_log) LOGGER << n << " IDs are read from [" + grm_id_file + "]." << std::endl;

    if (_id_map.empty()) {
        _fid = fid;
        _pid = pid;
        _indi_num = _fid.size();
        _sex.resize(_fid.size());
        init_keep();
    }

    return (n);
}

void GenotypeData::read_grm(std::string grm_file, std::vector<std::string>& grm_id, bool out_id_log, bool read_id_only, bool dont_read_N) {
    const int n = read_grm_id(grm_file, grm_id, out_id_log, read_id_only);
    if (read_id_only) return;
    DenseGRM::MatrixData data = DenseGRM::read(grm_file, n, _grm_bin_flag, dont_read_N, _within_family);
    _grm = data.matrix;
    if (!dont_read_N) _grm_N = data.counts;
}

void GenotypeData::read_grm_filenames(std::string merge_grm_file, std::vector<std::string>& grm_files, bool out_log) {
    grm_files = GRMMerge::readFileList(merge_grm_file, out_log);
}

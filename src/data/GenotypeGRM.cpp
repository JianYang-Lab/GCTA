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

int GenotypeData::read_grm_id(string grm_file, vector<string> &grm_id, bool out_id_log, bool read_id_only)
{
    // read GRM IDs
    string grm_id_file = grm_file + ".grm.id";
    if (out_id_log) LOGGER << "Reading IDs of the GRM from [" + grm_id_file + "]." << endl;
    ifstream i_grm_id(grm_id_file.c_str());
    if (!i_grm_id) LOGGER.e(0, "cannot open the file [" + grm_id_file + "] to read.");
    string str_buf, id_buf;
    vector<string> fid, pid;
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
        getline(i_grm_id, str_buf);
    }
    i_grm_id.close();
    int n = grm_id.size();
    if (out_id_log) LOGGER << n << " IDs are read from [" + grm_id_file + "]." << endl;

    if (_id_map.empty()) {
        _fid = fid;
        _pid = pid;
        _indi_num = _fid.size();
        _sex.resize(_fid.size());
        init_keep();
    }

    return (n);
}

void GenotypeData::read_grm(string grm_file, vector<string> &grm_id, bool out_id_log, bool read_id_only, bool dont_read_N)
{
    const int n = read_grm_id(grm_file, grm_id, out_id_log, read_id_only);
    if (read_id_only) return;
    DenseGRM::MatrixData data = DenseGRM::read(grm_file, n, _grm_bin_flag, dont_read_N, _within_family);
    _grm = data.matrix;
    if (!dont_read_N) _grm_N = data.counts;
}

void GenotypeData::rm_cor_indi(double grm_cutoff) {
    LOGGER << "Pruning the GRM with a cutoff of " << grm_cutoff << " ..." << endl;
    vector<string> removed_ID = GRMManipulation::correlatedSamples(_grm, _keep, _fid, _pid, grm_cutoff);
    update_id_map_rm(removed_ID, _id_map, _keep);
    LOGGER << "After pruning the GRM, there are " << _keep.size() << " individuals (" << removed_ID.size() << " individuals removed)." << endl;
}

void GenotypeData::adj_grm(double adj_grm_fac) {
    LOGGER << "Adjusting the GRM for sampling errors ..." << endl;
    GRMManipulation::adjust(_grm, _grm_N, _keep, adj_grm_fac);
}

void GenotypeData::dc(int dosage_compen) {
    LOGGER << "Parameterizing the GRM under the assumption of ";
    if (dosage_compen == 1) LOGGER << "full dosage compensation ..." << endl;
    else if (dosage_compen == 0) LOGGER << "no dosage compensation ..." << endl;
    GRMManipulation::dosageCompensate(_grm, _keep, _sex, dosage_compen);
}

void GenotypeData::read_grm_filenames(string merge_grm_file, vector<string> &grm_files, bool out_log) {
    grm_files = GRMMerge::readFileList(merge_grm_file, out_log);
}

#include "analysis/PCProjectWorkflow.h"

#include "analysis/PCALoading.h"
#include "analysis/ProjectLoading.h"
#include "analysis/REMLSampleLayout.h"

#include "data/GenotypeData.h"

#include "infra/Logger.h"

#include <fstream>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

PCProjectWorkflow::PCProjectWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), _options(std::move(options)) {
}

void PCProjectWorkflow::run() {
    switch (_options.operation) {
    case Operation::PcLoading:
        runPcLoading();
        break;
    case Operation::Project:
        runProject();
        break;
    }
}

void PCProjectWorkflow::runPcLoading() {
    // read eigenvectors and eigenvalues
    std::string eigenval_file = _options.pcFile + ".eigenval";
    std::ifstream in_eigenval(eigenval_file.c_str());
    if (!in_eigenval) LOGGER.e(0, "cannot open the file [" + eigenval_file + "] to read.");
    std::string eigenvec_file = _options.pcFile + ".eigenvec";
    std::ifstream in_eigenvec(eigenvec_file.c_str());
    if (!in_eigenvec) LOGGER.e(0, "cannot open the file [" + eigenvec_file + "] to read.");

    LOGGER << "Reading eigenvectors from [" + eigenvec_file + "]." << std::endl;
    std::vector<std::string> eigenvec_ID;
    std::vector<std::vector<std::string>> eigenvec_str;
    int eigenvec_num = read_fac(in_eigenvec, eigenvec_ID, eigenvec_str);
    LOGGER << eigenvec_num << " eigenvectors of " << eigenvec_ID.size() << " individuals are included from [" + eigenvec_file + "]." << std::endl;
    update_id_map_kp(eigenvec_ID, _id_map, _keep);

    const std::vector<double> eigenval_buf =
        PCALoading::readEigenvalues(in_eigenval, eigenvec_num, eigenval_file, eigenvec_file);

    const REMLSampleLayout::SampleMap sample_map =
        REMLSampleLayout::makeSampleMap(_fid, _pid, _keep);
    const int sample_count = _keep.size();
    if (sample_count < 1) LOGGER.e(0, "no individual is in common among the input files.");
    LOGGER << sample_count << " individuals in common between the input files are included in the analysis." << std::endl;

    eigenMatrix eigenvec(eigenvec_num, sample_count);
    PCALoading::alignEigenvectors(eigenvec, eigenvec_ID, eigenvec_str, sample_map.idRows);

    if (_mu.empty()) calcu_mu();
    PCALoading::Input input{_include, _keep, _snp_1, _snp_2, _allele1, _ref_A, _other_A,
                            _snp_name, _mu, eigenvec, eigenval_buf};
    PCALoading::write(input, _out);
}

// This function changes the original _geno, _include, never use genotype variable after it!!
void PCProjectWorkflow::runProject() {
    ProjectLoading::Input input{_keep, _snp_1, _snp_2, _include, _snp_name, _allele1, _allele2, _ref_A, _fid, _pid};
    #ifdef SINGLE_PRECISION
    ProjectLoading::project<float>(_options.projectFile, _out, _options.projectN, input);
    #else
    ProjectLoading::project<double>(_options.projectFile, _out, _options.projectN, input);
    #endif
}

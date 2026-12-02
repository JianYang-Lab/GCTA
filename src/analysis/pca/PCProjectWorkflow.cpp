#include "analysis/pca/PCProjectWorkflow.h"

#include "analysis/pca/PCALoading.h"
#include "analysis/pca/ProjectLoading.h"
#include "analysis/reml/REMLSampleLayout.h"

#include "individual/GenotypeData.h"

#include "infra/Logger.h"

#include <fstream>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

PCProjectWorkflow::PCProjectWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), options_(std::move(options)) {
}

void PCProjectWorkflow::run() {
    switch (options_.operation) {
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
    std::string eigenval_file = options_.pcFile + ".eigenval";
    std::ifstream in_eigenval(eigenval_file.c_str());
    if (!in_eigenval) LOGGER.e(0, "cannot open the file [" + eigenval_file + "] to read.");
    std::string eigenvec_file = options_.pcFile + ".eigenvec";
    std::ifstream in_eigenvec(eigenvec_file.c_str());
    if (!in_eigenvec) LOGGER.e(0, "cannot open the file [" + eigenvec_file + "] to read.");

    LOGGER << "Reading eigenvectors from [" + eigenvec_file + "]." << std::endl;
    std::vector<std::string> eigenvec_ID;
    std::vector<std::vector<std::string>> eigenvec_str;
    int eigenvec_num = read_fac(in_eigenvec, eigenvec_ID, eigenvec_str);
    LOGGER << eigenvec_num << " eigenvectors of " << eigenvec_ID.size() << " individuals are included from [" + eigenvec_file + "]." << std::endl;
    update_id_map_kp(eigenvec_ID, id_map_, keep_);

    const std::vector<double> eigenval_buf =
        PCALoading::readEigenvalues(in_eigenval, eigenvec_num, eigenval_file, eigenvec_file);

    const REMLSampleLayout::SampleMap sample_map =
        REMLSampleLayout::makeSampleMap(fid_, pid_, keep_);
    const int sample_count = keep_.size();
    if (sample_count < 1) LOGGER.e(0, "no individual is in common among the input files.");
    LOGGER << sample_count << " individuals in common between the input files are included in the analysis." << std::endl;

    eigenMatrix eigenvec(eigenvec_num, sample_count);
    PCALoading::alignEigenvectors(eigenvec, eigenvec_ID, eigenvec_str, sample_map.idRows);

    if (mu_.empty()) calcu_mu();
    PCALoading::Input input{include_, keep_, snp_1_, snp_2_, allele1_, ref_A_, other_A_,
                            snp_name_, mu_, eigenvec, eigenval_buf};
    PCALoading::write(input, out_);
}

// This function changes the original geno_, include_, never use genotype variable after it!!
void PCProjectWorkflow::runProject() {
    ProjectLoading::Input input{keep_, snp_1_, snp_2_, include_, snp_name_, allele1_, allele2_, ref_A_, fid_, pid_};
    #ifdef SINGLE_PRECISION
    ProjectLoading::project<float>(options_.projectFile, out_, options_.projectN, input);
    #else
    ProjectLoading::project<double>(options_.projectFile, out_, options_.projectN, input);
    #endif
}

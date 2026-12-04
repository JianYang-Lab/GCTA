#include "analysis/pca/PCProjectWorkflow.h"

#include "analysis/pca/PCALoading.h"
#include "analysis/pca/ProjectLoading.h"
#include "analysis/reml/REMLSampleLayout.h"

#include "data/individual/GenotypeData.h"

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
    switch (options_.operation_) {
    case Operation::PcLoading:
        run_pc_loading();
        break;
    case Operation::Project:
        run_project();
        break;
    }
}

void PCProjectWorkflow::run_pc_loading() {
    // read eigenvectors and eigenvalues
    std::string eigenval_file = options_.pc_file_ + ".eigenval";
    std::ifstream in_eigenval(eigenval_file.c_str());
    if (!in_eigenval) LOGGER.e(0, "cannot open the file [" + eigenval_file + "] to read.");
    std::string eigenvec_file = options_.pc_file_ + ".eigenvec";
    std::ifstream in_eigenvec(eigenvec_file.c_str());
    if (!in_eigenvec) LOGGER.e(0, "cannot open the file [" + eigenvec_file + "] to read.");

    LOGGER << "Reading eigenvectors from [" + eigenvec_file + "]." << std::endl;
    std::vector<std::string> eigenvec_id;
    std::vector<std::vector<std::string>> eigenvec_str;
    int eigenvec_num = read_fac(in_eigenvec, eigenvec_id, eigenvec_str);
    LOGGER << eigenvec_num << " eigenvectors of " << eigenvec_id.size() << " individuals are included from [" + eigenvec_file + "]." << std::endl;
    update_id_map_kp(eigenvec_id, id_map_, keep_);

    const std::vector<double> eigenval_buf =
        pca_loading::read_eigenvalues(in_eigenval, eigenvec_num, eigenval_file, eigenvec_file);

    const reml_sample_layout::SampleMap sample_map =
        reml_sample_layout::make_sample_map(fid_, pid_, keep_);
    const int sample_count = keep_.size();
    if (sample_count < 1) LOGGER.e(0, "no individual is in common among the input files.");
    LOGGER << sample_count << " individuals in common between the input files are included in the analysis." << std::endl;

    EigenMatrix eigenvec(eigenvec_num, sample_count);
    pca_loading::align_eigenvectors(eigenvec, eigenvec_id, eigenvec_str, sample_map.id_rows_);

    if (mu_.empty()) calcu_mu();
    pca_loading::Input input{include_, keep_, snp_1_, snp_2_, allele1_, ref_a_, other_a_,
                             snp_name_, mu_, eigenvec, eigenval_buf};
    pca_loading::write(input, out_);
}

// This function changes the original geno_, include_, never use genotype variable after it!!
void PCProjectWorkflow::run_project() {
    project_loading::Input input{keep_, snp_1_, snp_2_, include_, snp_name_, allele1_, allele2_, ref_a_, fid_, pid_};
    #ifdef SINGLE_PRECISION
    project_loading::project<float>(options_.project_file_, out_, options_.project_n_, input);
    #else
    project_loading::project<double>(options_.project_file_, out_, options_.project_n_, input);
    #endif
}

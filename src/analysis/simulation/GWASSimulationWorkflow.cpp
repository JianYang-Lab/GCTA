#include "analysis/simulation/GWASSimulationWorkflow.h"

#include "analysis/simulation/GWASSimulation.h"

#include "individual/GenotypeData.h"

#include "infra/Logger.h"
#include "infra/random_normal.h"
#include "infra/string_utils.h"

#include <Eigen/Dense>

#include <ostream>
#include <string>
#include <utility>
#include <vector>

GWASSimulationWorkflow::GWASSimulationWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), options_(std::move(options)) {
}

void GWASSimulationWorkflow::run() {
    const bool caseControl = options_.caseCount > 0 || options_.controlCount > 0;

    LOGGER << "Simulation parameters:" << std::endl;
    LOGGER << "Number of simulation replicate(s) = " << options_.replicates << " (Default = 1)" << std::endl;
    LOGGER << "Heritability " << (caseControl ? "of liability = " : " = ") << options_.heritability << " (Default = 0.1)" << std::endl;
    if (caseControl) {
        LOGGER << "Disease prevalence = " << options_.prevalence << " (Default = 0.1)" << std::endl;
        LOGGER << "Number of cases = " << options_.caseCount << std::endl;
        LOGGER << "Number of controls = " << options_.controlCount << std::endl;
    }
    LOGGER << std::endl;

    // Read QTL file
    GWASSimulation::QtlFile qtl = GWASSimulation::readQtlFile(options_.qtlFile, snp_name_map_);
    std::vector<std::string> qtl_name = std::move(qtl.names);
    std::vector<int> qtl_pos = std::move(qtl.positions);
    std::vector<int> have_eff = std::move(qtl.haveEffects);
    std::vector<double> qtl_eff = std::move(qtl.effects);
    const auto qtl_num = static_cast<int>(qtl_pos.size());
    update_id_map_kp(qtl_name, snp_name_map_, include_);

    // Generate QTL effects
    if (options_.heritability > 0.0) {
        int generated = 0;
        for (int i = 0; i < qtl_num; i++) {
            if (have_eff[i] == 0) {
                qtl_eff[i] = RandomNormal::gasdev(options_.seed);
                generated++;
            }
        }
        if (qtl_num - generated > 0) LOGGER << qtl_num - generated << " user-specified QTL effects." << std::endl;
        if (generated > 0) LOGGER << generated << " unspecified QTL effects are generated from standard normal distribution." << std::endl;

        // include_ is sorted by marker position while the QTL rows keep the file
        // order, so both effect vectors are reordered to the marker order.
        std::vector<std::string> vs_buf(qtl_num);
        for (int i = 0; i < qtl_num; i++) vs_buf[i] = snp_name_[include_[i]];
        std::vector<int> indx;
        lookupIndices(vs_buf, qtl_name, indx);
        qtl_name = vs_buf;
        std::vector<double> qtl_eff_buf(qtl_eff);
        std::vector<int> qtl_pos_buf(qtl_pos);
        for (int i = 0; i < qtl_num; i++) {
            qtl_eff[i] = qtl_eff_buf[indx[i]];
            qtl_pos[i] = qtl_pos_buf[indx[i]];
        }
    } else {
        qtl_eff.clear();
        qtl_eff.resize(qtl_num, 0.0);
    }

    // Calculate allele frequency
    Eigen::MatrixXf genotypes;
    make_x_mat(genotypes);
    eigenVector sd_snp;
    std_x_mat(genotypes, sd_snp, false, true, options_.effectModel == 0);

    if (options_.emBayesB && !options_.outputCausal) update_id_map_rm(qtl_name, snp_name_map_, include_);
    int seed = options_.seed;
    GWASSimulation::NormalGenerator generator = [&seed] { return RandomNormal::gasdev(seed); };
    GWASSimulation::Input input{
        options_.replicates,
        options_.caseCount,
        options_.controlCount,
        indi_num_,
        options_.heritability,
        options_.prevalence,
        options_.emBayesB,
        qtl_name,
        qtl_pos,
        qtl_eff,
        genotypes,
        keep_,
        include_,
        ref_a_,
        fid_,
        pid_,
        mu_,
        snp_1_,
        snp_2_,
        generator,
        out_,
    };
    GWASSimulation::run(input);
}

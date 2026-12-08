#include "analysis/simulation/GWASSimulationWorkflow.h"

#include "analysis/simulation/GWASSimulation.h"

#include "data/individual/GenotypeData.h"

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
    const bool case_control = options_.case_count_ > 0 || options_.control_count_ > 0;

    LOGGER << "Simulation parameters:" << std::endl;
    LOGGER << "Number of simulation replicate(s) = " << options_.replicates_ << " (Default = 1)" << std::endl;
    LOGGER << "Heritability " << (case_control ? "of liability = " : " = ") << options_.heritability_ << " (Default = 0.1)" << std::endl;
    if (case_control) {
        LOGGER << "Disease prevalence = " << options_.prevalence_ << " (Default = 0.1)" << std::endl;
        LOGGER << "Number of cases = " << options_.case_count_ << std::endl;
        LOGGER << "Number of controls = " << options_.control_count_ << std::endl;
    }
    LOGGER << std::endl;

    // Read QTL file
    gwas_simulation::QtlFile qtl = gwas_simulation::read_qtl_file(options_.qtl_file_, snp_name_map_);
    std::vector<std::string> qtl_name = std::move(qtl.names_);
    std::vector<int> qtl_pos = std::move(qtl.positions_);
    std::vector<int> have_eff = std::move(qtl.have_effects_);
    std::vector<double> qtl_eff = std::move(qtl.effects_);
    const auto qtl_num = static_cast<int>(qtl_pos.size());
    update_id_map_kp(qtl_name, snp_name_map_, include_);

    // Restart the stream so that a repeated in-process run with the same seed
    // cannot inherit the previous run's generator position or cached pair.
    random_normal::seed_random_normal(options_.seed_);

    // Generate QTL effects
    if (options_.heritability_ > 0.0) {
        int generated = 0;
        for (int i = 0; i < qtl_num; i++) {
            if (have_eff[i] == 0) {
                qtl_eff[i] = random_normal::gasdev(options_.seed_);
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
        lookup_indices(vs_buf, qtl_name, indx);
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
    EigenVector sd_snp;
    std_x_mat(genotypes, sd_snp, false, true, options_.effect_model_ == 0);

    if (options_.em_bayes_b_ && !options_.output_causal_) update_id_map_rm(qtl_name, snp_name_map_, include_);
    int seed = options_.seed_;
    gwas_simulation::NormalGenerator generator = [&seed] { return random_normal::gasdev(seed); };
    gwas_simulation::Input input{
        options_.replicates_,
        options_.case_count_,
        options_.control_count_,
        indi_num_,
        options_.heritability_,
        options_.prevalence_,
        options_.em_bayes_b_,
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
    gwas_simulation::run(input);
}

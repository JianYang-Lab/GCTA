#pragma once

#include <string>

struct MROptions {
    std::string out_;
    std::string exposure_list_;
    std::string outcome_list_;
    std::string mtcojo_list_;
    std::string mtcojo_bxy_file_;
    std::string ref_ld_dir_;
    std::string w_ld_dir_;
    double freq_thresh_ = 0.2;
    double gwas_thresh_ = 5e-8;
    double global_heidi_thresh_ = 0.01;
    double std_heidi_thresh_ = 0.01;
    double ld_fdr_thresh_ = 0.05;
    double clump_wind_size_ = 10000;
    double clump_r2_thresh_ = 0.05;
    int nsnp_gsmr_ = 10;
    int gsmr_direction_ = 0;
    int gsmr_so_alg_ = -9;
    int gsmr_beta_version_ = 0;
    bool effect_plot_ = false;
};

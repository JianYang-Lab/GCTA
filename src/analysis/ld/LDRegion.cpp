#include "analysis/ld/LDRegion.h"

#include "analysis/ld/LDScore.h"

#include "infra/Logger.h"

#include <algorithm>
#include <fstream>
#include <ostream>
#include <string>
#include <vector>

ld_region::Score ld_region::read_score(std::ifstream& input, const std::string& filename) {
    std::string line;
    int count = 0;
    std::getline(input, line);
    while (std::getline(input, line)) {
        if (line.size() > 0) count++;
    }
    input.close();
    input.open(filename.c_str());

    Score score;
    score.count_ = count;
    score.snp_names_.resize(count);
    score.chromosomes_.resize(count);
    score.positions_.resize(count);
    score.mu_.resize(count);
    score.mean_rsq_.resize(count);
    score.snp_num_.resize(count);
    score.max_rsq_.resize(count);
    score.ldscore_.resize(count);

    int i = 0;
    std::getline(input, line);
    while (input) {
        input >> line;
        if (input.eof() || line.size() < 1) break;
        score.snp_names_[i] = line;
        if (!(input >> score.chromosomes_[i])) LOGGER.e(0, "in the file [" + filename + "].");
        if (!(input >> score.positions_[i])) LOGGER.e(0, "in the file [" + filename + "].");
        if (!(input >> score.mu_[i])) LOGGER.e(0, "in the file [" + filename + "].");
        score.mu_[i] *= 2.0;
        if (!(input >> score.mean_rsq_[i])) LOGGER.e(0, "in the file [" + filename + "].");
        if (!(input >> score.snp_num_[i])) LOGGER.e(0, "in the file [" + filename + "].");
        if (!(input >> score.max_rsq_[i])) LOGGER.e(0, "in the file [" + filename + "].");
        if (!(input >> score.ldscore_[i])) LOGGER.e(0, "in the file [" + filename + "].");
        std::getline(input, line);
        i++;
    }
    input.close();
    return score;
}

ld_region::Partitions ld_region::partition(const ld_score::Input& input, int segment_bp, int window_snp) {
    const unsigned long num_marker = input.include_.size();
    Partitions result;
    result.primary_.push_back(0);
    bool chromosome_start = true;
    int previous_length = 0;
    for (unsigned long i = 1, j = 0; i < num_marker; i++) {
        if (i == num_marker - 1) {
            if (!chromosome_start && previous_length < 0.5 * window_snp) result.primary_[j - 1] = result.primary_[j] = num_marker - 1;
            else result.primary_.push_back(num_marker - 1);
        } else if (input.chromosomes_[input.include_[i]] != input.chromosomes_[input.include_[result.primary_[j]]]) {
            if (!chromosome_start && previous_length < 0.5 * window_snp) {
                result.primary_[j - 1] = i - 1;
                result.primary_[j] = i;
            } else {
                result.primary_.push_back(i - 1);
                j++;
                result.primary_.push_back(i);
                j++;
            }
            chromosome_start = true;
        } else if ((input.positions_[input.include_[i]] - input.positions_[input.include_[result.primary_[j]]] > segment_bp) &&
                   (i - result.primary_[j] > static_cast<unsigned long>(window_snp))) {
            previous_length = i - result.primary_[j];
            chromosome_start = false;
            result.primary_.push_back(i - 1);
            j++;
            result.primary_.push_back(i);
            j++;
        }
    }
    std::stable_sort(result.primary_.begin(), result.primary_.end());
    result.primary_.erase(std::unique(result.primary_.begin(), result.primary_.end()), result.primary_.end());

    for (std::size_t i = 1; i < result.primary_.size() && result.primary_.size() > 2; i++) {
        if (input.chromosomes_[input.include_[result.primary_[i - 1]]] == input.chromosomes_[input.include_[result.primary_[i]]] &&
            result.primary_[i] - result.primary_[i - 1] > 1) {
            const int midpoint = (result.primary_[i - 1] + result.primary_[i]) / 2;
            result.secondary_.push_back(midpoint);
            result.secondary_.push_back(midpoint + 1);
        }
    }
    return result;
}

void ld_region::write(const ld_score::Input& input, int segment_bp, bool dominance,
                      const std::vector<std::string>& snp_names, const std::vector<double>& mu,
                      const std::vector<float>& mean_rsq, const std::vector<float>& snp_num,
                      const std::vector<float>& max_rsq, const std::vector<float>& ldscore,
                      const std::string& output_prefix) {
    const int num_marker = input.include_.size();
    LOGGER << "Calculating regional mean LD score (region width =  " << segment_bp / 1000
           << "Kb with an overlap of " << segment_bp / 2000 << "Kb between regions) ... " << std::endl;

    Partitions partitions = ld_region::partition(input, segment_bp);
    int size = 0;
    int mean_size = 0;
    int count = 0;
    for (std::size_t i = 0; i + 1 < partitions.primary_.size(); i++) {
        size = partitions.primary_[i + 1] - partitions.primary_[i] + 1;
        if (size > 2) {
            mean_size += size;
            count++;
        }
    }
    if (count == 0) LOGGER.e(0, "no region contains at least 3 SNPs; cannot calculate regional LD score.");
    mean_size /= count;
    partitions = ld_region::partition(input, 0, mean_size);

    std::vector<double> regional(num_marker);
    for (std::size_t i = 0; i + 1 < partitions.primary_.size(); i++) {
        size = partitions.primary_[i + 1] - partitions.primary_[i] + 1;
        if (size < 3) continue;
        double score = 0.0;
        for (int j = partitions.primary_[i]; j <= partitions.primary_[i + 1]; j++) score += ldscore[j];
        score /= static_cast<double>(size);
        for (int j = partitions.primary_[i]; j <= partitions.primary_[i + 1]; j++) regional[j] = score;
    }
    for (std::size_t i = 0; i + 1 < partitions.secondary_.size(); i++) {
        size = partitions.secondary_[i + 1] - partitions.secondary_[i] + 1;
        if (size < 3) continue;
        double score = 0.0;
        for (int j = partitions.secondary_[i]; j <= partitions.secondary_[i + 1]; j++) score += ldscore[j];
        score /= static_cast<double>(size);
        for (int j = partitions.secondary_[i]; j <= partitions.secondary_[i + 1]; j++) regional[j] = 0.5 * (score + regional[j]);
    }

    const std::string filename = output_prefix + (dominance ? ".d.score.ld" : ".score.ld");
    LOGGER << "Writing the regional LD score to file [" + filename + "] ..." << std::endl;
    std::ofstream output(filename.data());
    if (!output) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    output << "SNP chr bp freq mean_rsq snp_num max_rsq ldscore_SNP ldscore_region" << std::endl;
    for (int i = 0; i < num_marker; i++) {
        output << snp_names[input.include_[i]] << " " << input.chromosomes_[input.include_[i]] << " "
               << input.positions_[input.include_[i]] << " " << 0.5 * mu[input.include_[i]];
        output << " " << mean_rsq[i] << " " << snp_num[i] << " " << max_rsq[i] << " " << ldscore[i] << " " << regional[i] << "\n";
    }
}

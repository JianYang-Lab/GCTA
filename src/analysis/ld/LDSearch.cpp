#include "analysis/ld/LDSearch.h"

#include "analysis/fastgwa/LinearRegression.h"
#include "analysis/stat/StatLib.h"

#include "infra/Logger.h"

#include <algorithm>
#include <fstream>
#include <map>
#include <ostream>
#include <string>
#include <vector>

LDSearch::Result LDSearch::estimate(const Input& input) {
    const int targetCount = input.targets.size();
    Result result;
    result.snp.resize(targetCount);
    result.correlations.resize(targetCount);
    result.r2.resize(targetCount);
    result.mdR2.resize(targetCount);
    result.maxR2.resize(targetCount);
    result.maxR2Snp.resize(targetCount);
    result.dL.resize(targetCount);
    result.dR.resize(targetCount);
    result.snpCount.resize(targetCount);
    result.leftSnp.resize(targetCount);
    result.rightSnp.resize(targetCount);

    std::map<int, int> targetMap;
    for (int i = 0; i < targetCount; i++) targetMap.insert({input.include[input.targets[i]], i});
    LOGGER << "Parameters used to search for SNPs in LD with the given SNPs: window size="
           << static_cast<int>(input.windowSize * 0.001) << "Kb, significant level=" << input.alpha << std::endl;

    for (int i = 0; i < targetCount; i++) {
        std::vector<int> indices;
        std::vector<double> rSquaredValues;
        std::vector<double> rValues;
        int maxLeft = input.targets[i];
        int maxRight = input.targets[i];
        int left = input.targets[i];
        int right = input.targets[i];
        std::vector<double> targetGenotypes;
        input.readGenotype(left, targetGenotypes);
        if (input.includeSelf) {
            indices.push_back(left);
            rSquaredValues.push_back(1.0);
            rValues.push_back(1.0);
        }

        while (true) {
            if (right == static_cast<int>(input.include.size()) - 1) break;
            if (input.chromosomes[input.include[right]] != input.chromosomes[input.include[right + 1]]) break;
            if (input.positions[input.include[right + 1]] - input.positions[input.include[input.targets[i]]] > input.windowSize) break;
            right++;
            if (targetMap.find(input.include[right]) != targetMap.end()) continue;
            std::vector<double> neighborGenotypes;
            input.readGenotype(right, neighborGenotypes);
            std::vector<double> fit;
            LinearRegression::fit(targetGenotypes, neighborGenotypes, fit, false);
            if (fit[2] < input.alpha) {
                maxRight = right;
                indices.push_back(right);
                rSquaredValues.push_back(fit[3]);
                rValues.push_back(fit[4]);
            }
        }

        while (true) {
            if (left == 0) break;
            if (input.chromosomes[input.include[left]] != input.chromosomes[input.include[left - 1]]) break;
            if (input.positions[input.include[input.targets[i]]] - input.positions[input.include[left - 1]] > input.windowSize) break;
            left--;
            if (targetMap.find(input.include[left]) != targetMap.end()) continue;
            std::vector<double> neighborGenotypes;
            input.readGenotype(left, neighborGenotypes);
            std::vector<double> fit;
            LinearRegression::fit(targetGenotypes, neighborGenotypes, fit, false);
            if (fit[2] < input.alpha) {
                maxLeft = left;
                indices.insert(indices.begin(), left);
                rSquaredValues.insert(rSquaredValues.begin(), fit[3]);
                rValues.insert(rValues.begin(), fit[4]);
            }
        }

        if (indices.empty()) {
            result.snpCount[i] = 0;
            result.dL[i] = 0;
            result.dR[i] = 0;
            result.leftSnp[i] = "NA";
            result.rightSnp[i] = "NA";
            result.correlations[i].push_back(0.0);
            result.snp[i].emplace_back("NA");
            result.r2[i] = 0.0;
            result.mdR2[i] = 0.0;
            result.maxR2[i] = 0.0;
            result.maxR2Snp[i] = "NA";
        } else {
            result.snpCount[i] = indices.size();
            result.dL[i] = input.positions[input.include[input.targets[i]]] - input.positions[input.include[maxLeft]];
            result.dR[i] = input.positions[input.include[maxRight]] - input.positions[input.include[input.targets[i]]];
            result.leftSnp[i] = input.snpNames[input.include[maxLeft]];
            result.rightSnp[i] = input.snpNames[input.include[maxRight]];
            for (int j = 0; j < result.snpCount[i]; j++) {
                result.correlations[i].push_back(rValues[j]);
                result.snp[i].push_back(input.snpNames[input.include[indices[j]]]);
            }
            result.r2[i] = StatLib::mean(rSquaredValues);
            result.mdR2[i] = StatLib::median(rSquaredValues);
            const int maxIndex = std::max_element(rSquaredValues.begin(), rSquaredValues.end()) - rSquaredValues.begin();
            result.maxR2[i] = rSquaredValues[maxIndex];
            result.maxR2Snp[i] = result.snp[i][maxIndex];
        }
        LOGGER << i + 1 << " of " << targetCount << " target SNPs.\r";
    }
    return result;
}

void LDSearch::writeBlocks(const Input& input, const std::vector<double>& mu,
                           const std::string& outputPrefix) {
    const Result result = estimate(input);
    const int targetCount = input.targets.size();

    std::string filename = outputPrefix + ".rsq.ld";
    std::ofstream summary(filename);
    if (!summary) LOGGER.e(0, "cannot open the file [" + filename + "] to save result!");
    summary << "target_SNP\tfreq\tL_region\tR_region\tL_snp\tR_snp\tnSNPs\tmean_rsq\tmedian_rsq\tmax_rsq\tmax_rsq_snp" << std::endl;
    for (int i = 0; i < targetCount; i++) {
        summary << input.snpNames[input.include[input.targets[i]]] << "\t"
                << 0.5 * mu[input.include[input.targets[i]]] << "\t"
                << result.dL[i] << "\t" << result.dR[i] << "\t"
                << result.leftSnp[i] << "\t" << result.rightSnp[i] << "\t"
                << result.snpCount[i] << "\t" << result.r2[i] << "\t" << result.mdR2[i] << "\t"
                << result.maxR2[i] << "\t" << result.maxR2Snp[i] << std::endl;
    }
    summary.close();

    filename = outputPrefix + ".r.ld";
    std::ofstream correlations(filename);
    if (!correlations) LOGGER.e(0, "cannot open the file [" + filename + "] to save result.");
    for (int i = 0; i < targetCount; i++) {
        for (double value : result.correlations[i]) correlations << value << " ";
        correlations << std::endl;
    }
    correlations.close();

    filename = outputPrefix + ".snp.ld";
    std::ofstream snps(filename);
    if (!snps) LOGGER.e(0, "cannot open the file [" + filename + "] to save result.");
    for (int i = 0; i < targetCount; i++) {
        for (const auto& name : result.snp[i]) snps << name << " ";
        snps << std::endl;
    }
    snps.close();
    LOGGER << "Results have been saved in [" + outputPrefix + ".rsq.ld]" + ", [" + outputPrefix + ".r.ld]" + " and [" + outputPrefix + ".snp.ld].\n"
           << std::endl;
}

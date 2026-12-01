#ifndef ANNOTATION_FILE_H
#define ANNOTATION_FILE_H

#include <istream>
#include <map>
#include <string>
#include <vector>

namespace AnnotationFile {
    // Reads FID, IID and sex code (1/2/M/F), updating sex in id-map order.
    // Errors on unknown codes and when any kept individual is unconfirmed.
    int readSexCodes(std::istream &input, const std::map<std::string, int> &idMap,
                     const std::vector<int> &keep, int individualCount,
                     std::vector<int> &sex, const std::string &filename);
    // Reads SNP name and reference allele, updating refA/otherA and returning
    // the number of matched SNPs.
    int readRefAlleles(std::istream &input, const std::map<std::string, int> &snpNameMap,
                       const std::vector<std::string> &allele1,
                       const std::vector<std::string> &allele2,
                       std::vector<std::string> &refA,
                       std::vector<std::string> &otherA);
    // Reads SNP name, reference allele and frequency. mu is cleared and sized
    // to snpCount with zeros before applying fbuf*2 (or (1-fbuf)*2) updates.
    int readFrequencies(std::istream &input, const std::map<std::string, int> &snpNameMap,
                        const std::vector<std::string> &allele1,
                        const std::vector<std::string> &allele2,
                        const std::vector<std::string> &refA,
                        std::vector<double> &mu, int snpCount);
}

#endif

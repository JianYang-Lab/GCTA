#include "infra/string_utils.h"

#include <iostream>
#include <string>
#include <vector>

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

int main() {
    std::vector<std::string> fields{"stale"};
    if (split_fields("  alpha,beta;;gamma\t delta \n", fields) != 4 ||
        fields != std::vector<std::string>({"alpha", "beta", "gamma", "delta"})) {
        return fail("legacy string splitting failed");
    }
    if (split_fields("one::two|three", fields, ":|") != 3 ||
        fields != std::vector<std::string>({"one", "two", "three"})) {
        return fail("legacy string splitting with custom separators failed");
    }
    if (split_fields("alpha beta:gamma delta", fields, ":") != 2 ||
        fields != std::vector<std::string>({"alpha beta", "gamma delta"})) {
        return fail("legacy string splitting replaced the default separators");
    }
    if (split_fields("alpha\vbeta\rgamma", fields) != 3 ||
        fields != std::vector<std::string>({"alpha", "beta", "gamma"})) {
        return fail("legacy string splitting mishandled non-pool bytes");
    }
    fields.clear();
    if (split_fields(" ,;\t", fields) != 0 || !fields.empty()) {
        return fail("legacy string splitting accepted separator-only input");
    }
    fields = {"stale"};
    if (split_fields("", fields) != 0 || fields != std::vector<std::string>({"stale"})) {
        return fail("legacy string splitting cleared fields for empty input");
    }

    if (before_first("alpha/beta", '/') != "alpha" ||
        before_first("alpha/beta/gamma", '/') != "alpha" ||
        before_first("/beta", '/') != "" ||
        before_first("alpha//beta", '/') != "alpha" ||
        before_first("alpha/", '/') != "alpha" ||
        before_first("alpha", '/') != "" ||
        !before_first("", '/').empty()) {
        return fail("legacy first-string extraction failed");
    }
    if (after_last("alpha/beta", '/') != "beta" ||
        after_last("alpha/beta/gamma", '/') != "gamma" ||
        after_last("/beta", '/') != "beta" ||
        after_last("alpha//beta", '/') != "beta" ||
        !after_last("alpha/", '/').empty() ||
        after_last("alpha", '/') != "" ||
        !after_last("", '/').empty()) {
        return fail("legacy last-string extraction failed");
    }
    if (field_at(" alpha,beta;;gamma\t delta \n", 0) != "alpha" ||
        field_at(" alpha,beta;;gamma\t delta \n", 1) != "beta" ||
        field_at(" alpha,beta;;gamma\t delta \n", 2) != "gamma" ||
        field_at(" alpha,beta;;gamma\t delta \n", 3) != "delta") {
        return fail("legacy substring positions failed");
    }
    if (field_at("alpha.beta:gamma delta", 0) != "alpha.beta:gamma" ||
        field_at("alpha.beta:gamma delta", 1) != "delta") {
        return fail("legacy substring default tokenization failed");
    }

    std::string case_text = "MiXeD-Text 42!?";
    to_upper(case_text);
    if (case_text != "MIXED-TEXT 42!?") return fail("legacy uppercase conversion failed");
    to_lower(case_text);
    if (case_text != "mixed-text 42!?") return fail("legacy lowercase conversion failed");

    case_text = "ALREADY-UPPER 42";
    to_upper(case_text);
    if (case_text != "ALREADY-UPPER 42") return fail("legacy uppercase changed uppercase text");
    case_text = "already-lower 42";
    to_lower(case_text);
    if (case_text != "already-lower 42") return fail("legacy lowercase changed lowercase text");

    case_text = "0123456789 !\"#$%&'()*+,-./:;<=>?@[\\]^_`{|}~";
    const std::string punctuation = case_text;
    to_upper(case_text);
    to_lower(case_text);
    if (case_text != punctuation) return fail("legacy case conversion changed digits or punctuation");

    std::string empty_text;
    to_upper(empty_text);
    to_lower(empty_text);
    if (!empty_text.empty()) return fail("legacy case conversion changed empty text");

    const std::string high_bytes{"\x80\xC3\x84\xE9\xFF", 5};
    std::string high_text = high_bytes;
    to_upper(high_text);
    if (high_text != high_bytes) return fail("legacy uppercase changed non-ASCII bytes");
    to_lower(high_text);
    if (high_text != high_bytes) return fail("legacy lowercase changed non-ASCII bytes");

    std::vector<int> matches{7, 8};
    lookup_indices({"b", "a", "missing", "c"}, {"a", "b", "c"}, matches);
    if (matches != std::vector<int>({1, 0, -9, 2})) return fail("legacy id matching failed");
    lookup_indices({"b", "a"}, {"a", "b", "a"}, matches);
    if (matches != std::vector<int>({1, 0})) return fail("legacy id matching did not keep the first duplicate");
    lookup_indices({"a", "a", "b"}, {"a", "b"}, matches);
    if (matches != std::vector<int>({0, 0, 1})) return fail("legacy id matching did not repeat duplicate mappings");
    matches = {7, 8};
    lookup_indices({}, {"a"}, matches);
    if (!matches.empty()) return fail("legacy id matching did not clear the output");
    matches = {7, 8};
    lookup_indices({"a", "b"}, {}, matches);
    if (matches != std::vector<int>({-9, -9})) return fail("legacy id matching accepted an empty second list");

    return 0;
}

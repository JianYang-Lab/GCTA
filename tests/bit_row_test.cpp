#include "data/individual/BitRow.hpp"

#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <iostream>
#include <string>
#include <utility>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool check_row(const BitRow& row, std::initializer_list<bool> expected,
               const std::string& label) {
    if (!check(row.size() == expected.size(), label + " size differs")) return false;
    std::size_t i = 0;
    for (bool bit : expected) {
        if (!check(row[i] == bit, label + " bit " + std::to_string(i) + " differs")) return false;
        i++;
    }
    return true;
}

bool check_word_view(const BitRow& row, const std::string& label) {
    const std::uint64_t* words = row.data();
    if (!check(words != nullptr || row.word_count() == 0, label + " has no word view")) return false;
    for (std::size_t i = 0; i < row.size(); i++) {
        const bool word_bit = ((words[i / 64] >> (i % 64)) & std::uint64_t{1}) != 0;
        if (!check(row[i] == word_bit, label + " word view differs at bit " + std::to_string(i))) return false;
    }
    return true;
}

bool test_layout_across_words() {
    BitRow row(130);
    if (!check(row.size() == 130, "row size differs") ||
        !check(row.word_count() == 3, "row word count differs")) return false;
    row[0] = true;
    row[63] = true;
    row[64] = true;
    row[65] = true;
    const std::uint64_t* words = row.data();
    bool ok = check(words[0] == (std::uint64_t{1} | (std::uint64_t{1} << 63)),
                    "first word packing differs") &&
              check(words[1] == 3, "second word packing differs") &&
              check(words[2] == 0, "third word packing differs");
    ok = check(row[0] && row[63] && row[64] && row[65], "bits across a word boundary differ") && ok;
    ok = check(!row[1] && !row[62] && !row[66] && !row[129], "unset bit differs") && ok;
    row[0] = false;
    row[65] = false;
    ok = check(!row[0] && row[63] && row[64] && !row[65], "cleared bit differs") && ok;
    return ok && check_word_view(row, "layout");
}

bool test_bits_beyond_size() {
    BitRow row(65);
    row[64] = true;
    if (!check((row.data()[1] & ~std::uint64_t{1}) == 0, "bits beyond the size are set")) return false;
    for (std::size_t i = 0; i < 64; i++) row[i] = true;
    bool ok = check(row.size() == 65, "row size differs");
    for (std::size_t i = 0; i < 64; i++) {
        if (!check(row[i], "first-word bit differs")) return false;
    }
    return ok && check(row[64], "last bit differs") &&
           check((row.data()[1] & ~std::uint64_t{1}) == 0, "bits beyond the size were written") &&
           check_word_view(row, "beyond size");
}

bool test_resize() {
    BitRow empty;
    bool ok = check(empty.size() == 0 && empty.word_count() == 0, "default row is not empty");
    empty.resize(70);
    ok = check(empty.size() == 70 && empty.word_count() == 2, "grown row shape differs") && ok;
    empty[0] = true;
    empty[64] = true;
    empty.resize(130);
    ok = check(empty[0] && empty[64] && !empty[65] && !empty[129],
               "grown row does not zero the new bits") &&
         ok;
    empty[129] = true;
    empty.resize(66);
    ok = check(empty.size() == 66 && empty[0] && empty[64] && !empty[65],
               "shrunk row keeps its prefix") &&
         ok;
    ok = check((empty.data()[1] & ~std::uint64_t{1}) == 0, "shrunk row leaves bits beyond the size") && ok;
    empty.resize(64);
    ok = check(empty.size() == 64 && empty.word_count() == 1 && !empty[63],
               "shrunk row drops the tail word") &&
         ok;
    empty.resize(0);
    ok = check(empty.size() == 0 && empty.word_count() == 0, "resized row is not empty") && ok;
    empty.resize(3);
    empty[0] = true;
    empty[1] = true;
    empty[2] = true;
    empty.resize(5);
    ok = check_row(empty, {true, true, true, false, false}, "regrown row") && ok;
    empty.resize(2);
    return ok && check_row(empty, {true, true}, "reshrunk row") &&
           check((empty.data()[0] & ~std::uint64_t{3}) == 0, "reshrunk row leaves bits beyond the size");
}

bool test_chained_assignment() {
    BitRow row(4);
    row[1] = row[2] = true;
    bool ok = check(!row[0] && row[1] && row[2] && !row[3], "chained true assignment differs");
    row[0] = row[3] = false;
    ok = check(!row[0] && !row[3], "chained false assignment differs") && ok;
    row[0] = row[1];
    return ok && check(row[0] && row[1], "proxy assignment differs");
}

bool test_word_view() {
    BitRow row(130);
    for (std::size_t i = 0; i < row.size(); i += 3) row[i] = true;
    row[64] = true;
    row[129] = true;
    std::uint64_t first_word = 0;
    for (std::size_t i = 0; i < 64; i += 3) first_word |= std::uint64_t{1} << i;
    return check_word_view(row, "word view") &&
           check(row.data()[0] == first_word, "word view pattern differs") &&
           check(row.data()[2] == (std::uint64_t{1} << 1), "last word pattern differs");
}

bool test_move_and_copy() {
    BitRow row(70);
    row[64] = true;
    BitRow moved(std::move(row));
    bool ok = check(moved.size() == 70 && moved[64], "moved row differs") &&
              check(row.size() == 0 && row.word_count() == 0, "moved-from row is not empty");
    BitRow assigned;
    assigned = std::move(moved);
    ok = check(assigned.size() == 70 && assigned[64], "move-assigned row differs") && ok;
    ok = check(moved.size() == 0 && moved.word_count() == 0, "move-assigned-from row is not empty") && ok;
    BitRow copied(assigned);
    ok = check(copied.size() == 70 && copied[64], "copied row differs") && ok;
    BitRow copy_assigned;
    copy_assigned = copied;
    ok = check(copy_assigned.size() == 70 && copy_assigned[64], "copy-assigned row differs") && ok;
    copied[64] = false;
    return ok && check(copy_assigned[64] && !copied[64], "copied rows share storage") &&
           check(assigned[64], "copied row changed its source");
}

bool test_clear() {
    BitRow row(130);
    row[0] = true;
    row[129] = true;
    row.clear();
    bool ok = check(row.size() == 0 && row.word_count() == 0, "cleared row is not empty");
    row.resize(65);
    ok = check(row.word_count() == 2, "regrown row shape differs") && ok;
    for (std::size_t i = 0; i < row.size(); i++) {
        if (!check(!row[i], "cleared row was not zeroed")) return false;
    }
    return ok && check((row.data()[1] & ~std::uint64_t{1}) == 0, "cleared row has stale bits");
}

} // namespace

int main() {
    bool ok = true;
    ok = test_layout_across_words() && ok;
    ok = test_bits_beyond_size() && ok;
    ok = test_resize() && ok;
    ok = test_chained_assignment() && ok;
    ok = test_word_view() && ok;
    ok = test_move_and_copy() && ok;
    ok = test_clear() && ok;
    if (!ok) return 1;
    std::cout << "bit_row tests passed" << std::endl;
    return 0;
}

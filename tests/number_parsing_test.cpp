#include "infra/number_parsing.h"

#include <charconv>
#include <cmath>
#include <clocale>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <random>
#include <string>
#include <vector>

namespace {

int failures = 0;

void check(bool condition, const std::string& message) {
    if (condition) return;
    std::cerr << message << std::endl;
    failures++;
}

// Parses the whole text. A rejected text must leave the value untouched.
bool parse(const std::string& text, double& value) {
    value = 12345.0;
    const bool accepted = infra::parse_double(text.data(), text.data() + text.size(), value);
    check(accepted || value == 12345.0, "a rejected text changed the value: \"" + text + "\"");
    return accepted;
}

std::uint64_t bits_of(double value) {
    std::uint64_t bits = 0;
    std::memcpy(&bits, &value, sizeof bits);
    return bits;
}

void expect_value(const std::string& text, std::uint64_t expected) {
    double value = 0.0;
    check(parse(text, value) && bits_of(value) == expected, "value differs for \"" + text + "\"");
}

void expect_rejected(const std::string& text) {
    double value = 0.0;
    check(!parse(text, value), "accepted: \"" + text + "\"");
}

// The grammar and range rules of std::from_chars with chars_format::general,
// as libc++ applies them; the expected bit patterns were read off that
// function before the project stopped calling it.
bool test_grammar() {
    expect_value("1", 0x3ff0000000000000);
    expect_value("1.", 0x3ff0000000000000);
    expect_value("2.", 0x4000000000000000);
    expect_value(".5", 0x3fe0000000000000);
    expect_value("01.5", 0x3ff8000000000000);
    expect_value("1e5", 0x40f86a0000000000);
    expect_value("1E-2", 0x3f847ae147ae147b);
    expect_value("1e-2", 0x3f847ae147ae147b);
    expect_value("1e+2", 0x4059000000000000);
    expect_value("-2.5", 0xc004000000000000);
    expect_value("-0", 0x8000000000000000);
    expect_value("0.1", 0x3fb999999999999a);
    expect_value("0.30000000000000004", 0x3fd3333333333334);
    expect_value("1.0000000000000002", 0x3ff0000000000001);
    expect_value("1.7976931348623157e308", 0x7fefffffffffffff);
    // One unit in the last place above the largest double rounds down to it.
    expect_value("1.7976931348623158e308", 0x7fefffffffffffff);
    expect_value("2.2250738585072014e-308", 0x0010000000000000);
    // Subnormals are representable; a magnitude that rounds to zero is not.
    expect_value("1e-308", 0x000730d67819e8d2);
    expect_value("1e-320", 0x00000000000007e8);
    expect_value("5e-324", 0x0000000000000001);
    expect_value("4.9e-324", 0x0000000000000001);
    expect_value("2.5e-324", 0x0000000000000001);
    expect_value("0e-99999", 0x0000000000000000);
    expect_value("0e99999", 0x0000000000000000);

    // The infinity and NaN spellings parse; the payload of a NaN is the
    // library's choice.
    for (const std::string& spelling : {"inf", "INFINITY"}) {
        double value = 0.0;
        check(parse(spelling, value) && std::isinf(value) && value > 0.0, "positive infinity rejected");
    }
    double negative = 0.0;
    check(parse("-inf", negative) && std::isinf(negative) && negative < 0.0, "negative infinity rejected");
    for (const std::string& spelling : {"nan", "-nan", "nan(12)"}) {
        double value = 0.0;
        check(parse(spelling, value) && std::isnan(value), "NaN rejected: \"" + spelling + "\"");
    }

    // Out of range: an overflow and an underflow to zero.
    for (const std::string& spelling : {"1.7976931348623159e308", "1e400", "-1e400", "2e-324", "1e-324", "1e-400"}) {
        expect_rejected(spelling);
    }
    // Not a number: no leading whitespace and no leading plus sign.
    for (const std::string& spelling : {"", " ", "+", "+1", " 1", "\t1", "-", "--1", "abc", "e5", ".e5", ".", "e", "in"}) {
        expect_rejected(spelling);
    }
    // A number followed by something else: the whole range must be consumed.
    // chars_format::general has no hexadecimal form, so of "0x1" only the 0
    // is a number.
    for (const std::string& spelling : {"1abc", "1 2", "1,5", "1_0", "0x1", "0x1.8p1", "-0x1p1", "0X1P2", "0x", "1e", "1e+", "nan(", "1.2.3"}) {
        expect_rejected(spelling);
    }
    return failures == 0;
}

// Every finite double formatted by std::to_chars reads back bit for bit.
bool test_round_trip() {
    std::mt19937_64 random(20261209);
    char text[512];
    std::size_t checked = 0;
    for (int draw = 0; draw < 200000; draw++) {
        double number = 0.0;
        const std::uint64_t pattern = random();
        std::memcpy(&number, &pattern, sizeof number);
        if (!std::isfinite(number)) continue;
        const auto shortest = std::to_chars(text, text + sizeof text, number);
        double value = 0.0;
        if (!parse(std::string(text, shortest.ptr), value) || bits_of(value) != bits_of(number)) {
            check(false, "shortest form does not read back: " + std::string(text, shortest.ptr));
            break;
        }
        checked++;
    }
    check(checked > 150000, "too few finite values drawn");
    return failures == 0;
}

// A program locale with another decimal separator must not leak into the
// parser. Skipped, with a note, on a machine without such a locale.
bool test_locale_independent() {
    const char* const current = std::setlocale(LC_ALL, nullptr);
    const std::string previous = current ? current : "C";
    if (std::setlocale(LC_ALL, "de_DE.UTF-8") == nullptr) {
        std::cout << "de_DE.UTF-8 is not installed: the locale check did not run" << std::endl;
        return true;
    }
    char* stop = nullptr;
    const double naive = std::strtod("1.5", &stop);
    const bool comma_separator = naive == 1.0 && *stop == '.';
    double value = 0.0;
    const bool parsed = parse("1.5", value);
    std::setlocale(LC_ALL, previous.c_str());
    check(comma_separator, "de_DE.UTF-8 does not use a comma here: the locale check proves nothing");
    check(parsed && value == 1.5, "the program locale leaked into infra::parse_double");
    return failures == 0;
}

} // namespace

int main() {
    bool ok = true;
    ok = test_grammar() && ok;
    ok = test_round_trip() && ok;
    ok = test_locale_independent() && ok;
    if (!ok) return 1;
    std::cout << "number_parsing tests passed" << std::endl;
    return 0;
}

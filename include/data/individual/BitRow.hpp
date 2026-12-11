#pragma once

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

// One marker's hard-call plane: one bit per retained sample, packed into
// 64-bit words. Readers get the words read-only because the packing is part
// of the storage contract for callers that read a row a word at a time: bit i
// lies in word i / 64 at position i % 64, and every bit from size() to the end
// of the last word stays zero. Only the BED decoder writes whole words.
class BitRow {
  public:
    // Assigns one bit; it can stand in for the bit like std::vector<bool>::reference.
    class Reference {
      public:
        Reference(std::uint64_t* word, std::uint64_t mask) : word_(word), mask_(mask) {
        }
        Reference& operator=(bool value) {
            if (value) *word_ |= mask_;
            else *word_ &= ~mask_;
            return *this;
        }
        Reference& operator=(const Reference& other) {
            return *this = static_cast<bool>(other);
        }
        operator bool() const {
            return (*word_ & mask_) != 0;
        }

      private:
        std::uint64_t* word_;
        std::uint64_t mask_;
    };

    BitRow() = default;
    explicit BitRow(std::size_t size) : words_((size + 63) / 64), size_(size) {
    }
    BitRow(const BitRow&) = default;
    BitRow& operator=(const BitRow&) = default;
    BitRow(BitRow&& other) noexcept : words_(std::move(other.words_)), size_(other.size_) {
        other.size_ = 0;
    }
    BitRow& operator=(BitRow&& other) noexcept {
        words_ = std::move(other.words_);
        size_ = other.size_;
        other.size_ = 0;
        return *this;
    }

    void resize(std::size_t size) {
        const std::size_t word_count = (size + 63) / 64;
        if (size < size_ && word_count != 0 && size % 64 != 0) {
            words_[word_count - 1] &= (std::uint64_t{1} << (size % 64)) - 1;
        }
        words_.resize(word_count);
        size_ = size;
    }

    std::size_t size() const noexcept {
        return size_;
    }

    void clear() {
        words_.clear();
        size_ = 0;
    }

    bool operator[](std::size_t index) const {
        return ((words_[index / 64] >> (index % 64)) & std::uint64_t{1}) != 0;
    }

    Reference operator[](std::size_t index) {
        return Reference(&words_[index / 64], std::uint64_t{1} << (index % 64));
    }

    const std::uint64_t* data() const noexcept {
        return words_.data();
    }

    std::uint64_t* data() noexcept {
        return words_.data();
    }

    std::size_t word_count() const noexcept {
        return words_.size();
    }

  private:
    std::vector<std::uint64_t> words_;
    std::size_t size_ = 0;
};

using BitRows = std::vector<BitRow>;

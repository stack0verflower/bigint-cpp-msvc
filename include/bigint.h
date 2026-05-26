#pragma once

#include <vector>
#include <string>
#include <span>
#include <utility>

class BigInt;

// **********************************************************  KARATSUBSA  ***************************************************************************
namespace BigIntMath {
	static constexpr size_t KARATSUBA_THRESHOLD = 64;
	std::vector<uint32_t> karatsubaCore(std::span<const uint32_t> A, std::span<const uint32_t> B);
	std::vector<uint32_t> multiplyCore(std::span<const uint32_t> a, std::span<const uint32_t> b);
	std::vector<uint32_t> addSpans(std::span<const uint32_t> a, std::span<const uint32_t> b);
	void addVectorByOffset(std::vector<uint32_t>& result, const std::vector<uint32_t>& addend, size_t offset);
	std::vector<uint32_t> squareCore(std::span<const uint32_t> A);
	void subVectorsInPlace(std::vector<uint32_t>& target, const std::vector<uint32_t>& sub);

	// ********************************************************** DIVISION ALGORITHMS ********************************************************************
	uint64_t divide_by_scalar64(BigInt& dividend, uint64_t divisor);
	// ***************************************************************************************************************************************************

}
// ***************************************************************************************************************************************************
class BigInt {
public:
	// ****************************************************** DATA MEMBERS ****************************************************************************
	bool is_negative;
	bool is_small;

	// If value is small enough, we don't even need a massive limbs vector overhead (24 bytes).
	union {
		uint64_t small_val;
		std::vector<uint32_t> limbs;
	};
	// ************************************************************************************************************************************************

	void normalize();
	friend void additionCore(BigInt& a, const BigInt& b);
	friend void subtractionCore(const BigInt& a, BigInt& b);
	friend int compareMagnitudes(const BigInt& a, const BigInt& b);
	void applyArithmetic(const BigInt& b, bool flip_b_sign);
	std::pair<BigInt, BigInt> divMod(const BigInt& divisor) const;
	std::pair<BigInt, BigInt> absoluteDivCore(const BigInt& divisor) const;
	void transitionToLarge();

	static BigInt powerOfTwo(size_t k);

public:
	BigInt() : is_small(true), is_negative(false), small_val(0) {}

	explicit BigInt(uint64_t val) : is_small(true), is_negative(false), small_val(val) {}

	BigInt(long long val) : is_small(true), is_negative(val < 0) {
		small_val = is_negative ? static_cast<uint64_t>(-val) : static_cast<uint64_t>(val);
	}

	BigInt(std::string str);

	BigInt(const std::vector<uint32_t>& initial_limbs) : is_small(false), is_negative(false) {
		if (initial_limbs.empty()) new (&limbs) std::vector<uint32_t>(1, 0);
		else new (&limbs) std::vector<uint32_t>(initial_limbs);
	}

	// Core SVO features.
	// COPY constructor
	BigInt(const BigInt& other) : is_small(other.is_small), is_negative(other.is_negative) {
		if (is_small) small_val = other.small_val;
		else new (&limbs) std::vector<uint32_t>(other.limbs);	// Deep copy the warehouse safely
	}

	// MOVE constructor (for stealing from temporaries)
	BigInt(BigInt&& other) noexcept : is_small(other.is_small), is_negative(other.is_negative) {
		if (is_small) small_val = other.small_val;
		else new (&limbs) std::vector<uint32_t>(std::move(other.limbs));	// Steal the pointers

		/* We are essentially, stealing the pointers of limbs of other vector, so that we don't need to copy it. */
		// Neutralise the other object, so that it's destructor (vector) doesn't get called, deleting whole idea of stealing pointers to something deleted.
		other.is_small = true;
		other.small_val = 0;
		other.is_negative = false;
	}

	BigInt& operator=(const BigInt& other) {
		if (this == &other) return *this;	// No self assignment hassle.

		if (is_small && other.is_small) small_val = other.small_val;
		else if (!is_small && !other.is_small) limbs = other.limbs;	// vector copy.
		else if (is_small && !other.is_small) new (&limbs) std::vector<uint32_t>(other.limbs);
		else {
			limbs.~vector<uint32_t>();
			small_val = other.small_val;	// a = b, a is big, b is small, destory a's bigness by destroying vector, and assigning a small_value.
		}

		is_small = other.is_small;
		is_negative = other.is_negative;
		return *this;
	}

	// MOVE ASSIGNMENT (For: A = std::move(B);)
	BigInt& operator=(BigInt&& other) noexcept {
		if (this == &other) return *this;	// No self assignment hassle.

		if (is_small && other.is_small) small_val = other.small_val;
		else if (!is_small && !other.is_small) limbs = std::move(other.limbs);
		else if (is_small && !other.is_small) new (&limbs) std::vector<uint32_t>(std::move(other.limbs));
		else {
			limbs.~vector<uint32_t>();
			small_val = other.small_val;	
		}

		is_small = other.is_small;
		is_negative = other.is_negative;

		other.is_small = true;
		other.small_val = 0;

		return *this;
	}

	// ****************************************************************** Operators ***************************************************
	friend bool operator<(const BigInt& a, const BigInt& b);
	BigInt& operator+=(const BigInt& b);
	BigInt& operator-=(const BigInt& b);
	BigInt operator-() const;
	BigInt& operator*=(const BigInt& b);

	BigInt& operator<<=(size_t shift_amt);
	BigInt& operator>>=(size_t shift_amt);

	BigInt& operator++() { return *this += BigInt(1ULL); }
	BigInt operator++(int) { BigInt temp = *this; ++(*this); return temp; }
	BigInt& operator--() { return *this -= BigInt(1ULL); }
	BigInt operator--(int) { BigInt temp = *this; --(*this); return temp; }

	BigInt& operator/=(const BigInt& b);
	BigInt& operator%=(const BigInt& b);
	// ********************************************************************************************************************************

	std::string toString() const;

	~BigInt() {
		// If we rented a warehouse, aka vector, we MUST manually demolish it.
		// If it's just a small stack number, we do absolutely nothing!
		if (!is_small) {
			limbs.~vector<uint32_t>();
		}
	}
};

inline bool operator==(const BigInt& a, const BigInt& b) { return !(a < b) && !(b < a); }
inline bool operator!=(const BigInt& a, const BigInt& b) { return !(a == b); }
inline bool operator<=(const BigInt& a, const BigInt& b) { return (a < b) || (a == b); }
inline bool operator>(const BigInt& a, const BigInt& b) { return !(a <= b); }
inline bool operator>=(const BigInt& a, const BigInt& b) { return !(a < b); }

inline BigInt operator+(BigInt a, const BigInt& b) { a += b; return a; }
inline BigInt operator-(BigInt a, const BigInt& b) { a -= b; return a; }
inline BigInt operator*(BigInt a, const BigInt& b) { a *= b; return a; }

inline BigInt operator<<(BigInt a, size_t shift) { a <<= shift; return a; }
inline BigInt operator>>(BigInt a, size_t shift) { a >>= shift; return a; }

inline uint64_t calculateHardwareSeed(uint64_t D_top) {
	uint64_t high_dividend = 1ULL << 62;
	uint64_t low_dividend = 0;
	uint64_t remainder;

	// Strike with the MSVC 128-bit hardware divider
	// Because D_top's MSB is always 1 (it is >= 2^63), and high_dividend is 2^62,
	// the quotient is mathematically guaranteed to fit inside 64 bits without overflowing.
	return _udiv128(high_dividend, low_dividend, D_top, &remainder);
}

inline BigInt operator/(BigInt a, const BigInt& b) { a /= b; return a; }
inline BigInt operator%(BigInt a, const BigInt& b) { a %= b; return a; }

#include "bigint.h"
#include <cassert>
#include <stdexcept>
#include <algorithm>
#include <immintrin.h>
#include <intrin.h>
#include <cstdint>
#include <iostream>
#include <iomanip>
#include <bit>

// Pre-calculated powers of 10 for O(1) string parsing
static constexpr uint32_t POW_10[] = {
	1,
	10,
	100,
	1000,
	10000,
	100000,
	1000000,
	10000000,
	100000000,
	1000000000
};

void BigInt::normalize() {
	if (is_small) {
		if (small_val == 0) is_negative = false;
		return;
	}

	while (limbs.size() > 1 && limbs.back() == 0) limbs.pop_back();

	// SHRINK. if limbs.size() < 2, we have limb[0] and limb[1], 32 bit each. So, a 64 bit number, good enough to store in small_value.
	if (limbs.size() <= 2) {
		uint64_t new_small = 0;
		if (limbs.size() > 0) new_small = limbs[0];
		if (limbs.size() > 1) new_small |= (static_cast<uint64_t>(limbs[1]) << 32);	// Upper 32 bits of small_value is limbs[1].
		if (new_small == 0) is_negative = false;
		limbs.~vector<uint32_t>();
		is_small = true;
		small_val = new_small;
	}
}

void BigInt::applyArithmetic(const BigInt& b, bool flip_b_sign) {
	bool effective_b_sign = flip_b_sign ? !b.is_negative : b.is_negative;

	if (this->is_negative == effective_b_sign) {
		additionCore(*this, b);
	}
	else {
		int cmp = compareMagnitudes(*this, b);

		if (cmp == 0) {
			if (!this->is_small) this->limbs.~vector<uint32_t>();
			
			this->is_small = true;
			this->small_val = 0;
			this->is_negative = false;
		} else if (cmp == 1) {
			// Magnitude of 'b' > Magnitude of 'this'
			// Forced to make a copy once because we must subtract 'this' from 'b'
			BigInt temp = b;
			subtractionCore(*this, temp);

			*this = std::move(temp);      // O(1) pointer swap
			this->is_negative = effective_b_sign;     // Take sign of the larger magnitude
		} else {
			// Magnitude of 'this' > Magnitude of 'b'
			subtractionCore(b, *this);
		}
	}
}

std::pair<BigInt, BigInt> BigInt::divMod(const BigInt& divisor) const {
	auto [Q, R] = this->absoluteDivCore(divisor);
	if (!(Q.is_small && Q.small_val == 0)) Q.is_negative = (this->is_negative != divisor.is_negative);
	if (!(R.is_small && R.small_val == 0)) R.is_negative = this->is_negative;
	return { Q, R };
}

std::pair<BigInt, BigInt> BigInt::absoluteDivCore(const BigInt& divisor) const {
	BigInt abs_A = *this;    abs_A.is_negative = false;
	BigInt abs_D = divisor;  abs_D.is_negative = false;

	if (abs_D.is_small && abs_D.small_val == 0) throw std::invalid_argument("Division by zero");
	if (abs_A.is_small && abs_A.small_val == 0) return { BigInt(0ULL), BigInt(0ULL) };
	if (abs_A.is_small && abs_D.is_small) return { BigInt(abs_A.small_val / abs_D.small_val), BigInt(abs_A.small_val % abs_D.small_val) };

	size_t N = abs_D.is_small ? (64 - std::countl_zero(abs_D.small_val)) : (32 * abs_D.limbs.size() - std::countl_zero(abs_D.limbs.back()));
	size_t len_A = abs_A.is_small ? (abs_A.small_val == 0 ? 0 : 64 - std::countl_zero(abs_A.small_val)) : (32 * abs_A.limbs.size() - std::countl_zero(abs_A.limbs.back()));

	if (len_A < N) return { BigInt(0ULL), abs_A };

	size_t k = len_A + 64;

	uint64_t D_top;
	if (abs_D.is_small) {
		int shift = std::countl_zero(abs_D.small_val);
		D_top = abs_D.small_val << shift;
	}
	else {
		size_t sz = abs_D.limbs.size();
		uint32_t top_limb = abs_D.limbs[sz - 1];
		int shift = std::countl_zero(top_limb);

		D_top = (static_cast<uint64_t>(top_limb) << 32) | abs_D.limbs[sz - 2];
		if (shift > 0) {
			D_top <<= shift;
			if (sz >= 3) D_top |= (static_cast<uint64_t>(abs_D.limbs[sz - 3]) >> (32 - shift));
		}
	}

	uint64_t raw_seed = calculateHardwareSeed(D_top);
	BigInt X;
	X.small_val = raw_seed;

	size_t current_scale = N + 62;
	if (k > current_scale) X <<= (k - current_scale);
	else if (k < current_scale) X >>= (current_scale - k);

	int iterations = 0;
	size_t current_precision = 64;
	while (current_precision < k) {
		current_precision *= 2;
		iterations++;
	}

	// Add 2 buffer iterations to guarantee 100% convergence
	iterations += 2;

	BigInt two_k_plus_1 = BigInt::powerOfTwo(k + 1);

	for (int i = 0; i < iterations; ++i) {
		BigInt temp = abs_D * X;
		if (temp >= two_k_plus_1) break;
		BigInt diff = two_k_plus_1 - temp;
		X = X * diff;
		X >>= k;
	}

	BigInt Q_est = (abs_A * X) >> k;
	BigInt QD = Q_est * abs_D;

	while (QD > abs_A) {
		Q_est = Q_est - BigInt(1ULL);
		QD = QD - abs_D;
	}

	BigInt R = abs_A - QD;
	while (R >= abs_D) {
		Q_est = Q_est + BigInt(1ULL);
		R = R - abs_D;
	}

	return { Q_est, R };
}

void BigInt::transitionToLarge() {
	if (!is_small) return;

	uint64_t saved_val = small_val;	// Save value, assigning vector to union will override existing memory.
	new (&limbs) std::vector<uint32_t>();
	is_small = false;

	if (saved_val == 0) limbs.push_back(0);
	else {
		limbs.push_back(static_cast<uint32_t>(saved_val & 0xFFFFFFFF));

		// Push the upper 32 bits (only if they exist)
		uint32_t upper = static_cast<uint32_t>(saved_val >> 32);
		if (upper > 0) limbs.push_back(upper);
	}
}

BigInt BigInt::powerOfTwo(size_t k) {
	if (k < 64) return BigInt(1ULL << k);

	BigInt result;
	result.transitionToLarge();
	size_t num_limbs = k >> 5;
	size_t bit_index = k & 31;

	result.limbs.assign(num_limbs + 1, 0);	// Allocate exactly the right amount of memory, initialized to 0
	result.limbs.back() = 1U << bit_index;	// Turn on the exact target bit
	return result;
}

BigInt::BigInt(std::string str) : is_small(true), is_negative(false), small_val(0) {
	if (str.empty()) throw std::invalid_argument("Cannot parse empty string");
	size_t i = 0;

	while (i < str.length() && str[i] == ' ') i++;
	if (i == str.length()) throw std::invalid_argument("Cannot parse empty string");

	bool final_sign = false;
	if (str[i] == '-') {
		final_sign = true;
		i++;
	}
	if (i == str.length()) throw std::invalid_argument("No digits found");

	// We build the number in a temporary accumulator
	BigInt accumulator(0ULL);

	// Find the length of the first chunk (it might be less than 9 digits)
	size_t remaining_chars = str.length() - i;
	size_t first_chunk_len = remaining_chars % 9;
	if (first_chunk_len == 0) first_chunk_len = 9;

	// Horner's Method (or polynomial evaluation)
	while (i < str.length()) {
		size_t current_len = (i == (str.length() - remaining_chars)) ? first_chunk_len : 9;

		// Manual parsing to catch invalid letters
		uint32_t chunk_val = 0;
		for (size_t k = 0; k < current_len; ++k) {
			if (str[i + k] < '0' || str[i + k] > '9') {
				throw std::invalid_argument("Invalid character in string");
			}
			chunk_val = chunk_val * 10 + (str[i + k] - '0');
		}

		// Calculate the base multiplier (10^current_len). Similar to power_of_10 = 10 ** current_len. This is efficient O(1) lookup.
		// Don't use pow(a, b). That is floating point precision. We would have used IEEE floating point standards, which is quite slow, defeating our purpose. 
		uint32_t power_of_10 = POW_10[current_len];

		// Shift the accumulator over by multiplying, then add the new chunk
		accumulator *= BigInt(static_cast<uint64_t>(power_of_10));
		accumulator += BigInt(static_cast<uint64_t>(chunk_val));

		i += current_len;
	}

	// Steal the memory from the accumulator
	*this = std::move(accumulator);

	// Set the final sign, preventing "-0"
	if (this->is_small && this->small_val == 0) {
		this->is_negative = false;
	}
	else {
		this->is_negative = final_sign;
	}
}

BigInt& BigInt::operator+=(const BigInt& b) {
	if (is_small && b.is_small) {
		uint64_t sum = small_val + b.small_val;

		// OVERFLOW.
		if (sum < small_val) {
			this->transitionToLarge();
		}
		else {
			small_val = sum;
			return *this;
		}
	}

	// At this point, either this is big, or b is big.
	// CASE 1: b is big. transition this to large, and pivot it to applyArithmetic(); += operator, this modifies as per b.
	if (is_small) this->transitionToLarge();

	// CASE 2: b is small, a is big. Perform standard addition mechanism.
	if (b.is_small) {
		// Rip the 64-bit integer into two 32-bit hardware registers
		uint32_t b_low = static_cast<uint32_t>(b.small_val);
		uint32_t b_high = static_cast<uint32_t>(b.small_val >> 32);

		uint8_t carry = 0;

		// Add the first 32 bits (We know limbs ALWAYS has at least 2 chunks)
		carry = _addcarry_u32(carry, limbs[0], b_low, &limbs[0]);

		// Add the second 32 bits. limbs always has atleast 3 chunks.
		carry = _addcarry_u32(carry, limbs[1], b_high, &limbs[1]);

		for (size_t i = 2; i < limbs.size() && carry; ++i) carry = _addcarry_u32(carry, limbs[i], 0, &limbs[i]);
		
		if (carry) limbs.push_back(carry);
		return *this;
	}

	applyArithmetic(b, false);
	return *this;
}

BigInt& BigInt::operator-=(const BigInt& b) {
	// This is virtual sign flip up. Flipping without copying.
	if (is_small && b.is_small) {
		if (small_val >= b.small_val) {
			small_val -= b.small_val;
		}
		else {
			small_val = b.small_val - small_val; 
			is_negative = !is_negative;
		}

		if (small_val == 0) is_negative = false;
		return *this;
	}

	if (!is_small && b.is_small) {
		uint32_t b_low = static_cast<uint32_t>(b.small_val);
		uint32_t b_high = static_cast<uint32_t>(b.small_val >> 32);

		uint8_t borrow = 0;

		borrow = _subborrow_u32(borrow, limbs[0], b_low, &limbs[0]);
		borrow = _subborrow_u32(borrow, limbs[1], b_high, &limbs[1]);

		for (size_t i = 2; i < limbs.size() && borrow; ++i) borrow = _subborrow_u32(borrow, limbs[i], 0, &limbs[i]);

		this->normalize();
		return *this;

	} else if (is_small && !b.is_small) {
		// You make a = b, by copying b into a. Then, you subtract previous small value from a.
		uint64_t saved_small_val = small_val;
		new (&limbs) std::vector<uint32_t>(b.limbs);	// Build the Warehouse and copy 'b's massive vector into this.
		is_small = false;

		is_negative = !is_negative;	// Subtracting larger number from smaller number.

		uint32_t val_low = static_cast<uint32_t>(saved_small_val);
		uint32_t val_high = static_cast<uint32_t>(saved_small_val >> 32);

		uint8_t borrow = 0;

		borrow = _subborrow_u32(borrow, limbs[0], val_low, &limbs[0]);
		borrow = _subborrow_u32(borrow, limbs[1], val_high, &limbs[1]);

		for (size_t i = 2; i < limbs.size() && borrow; ++i) borrow = _subborrow_u32(borrow, limbs[i], 0, &limbs[i]);
		
		this->normalize();
		return *this;
	}

	applyArithmetic(b, true);
	return *this;
}

BigInt BigInt::operator-() const {
	BigInt result = *this;

	// Flip bits if value is strictly non-zero.
	if (!(result.limbs.size() == 1) && !(result.limbs[0] == 0)) result.is_negative = !result.is_negative;
	return result;
}

BigInt& BigInt::operator*=(const BigInt& b) {
	// Fast case, if a is zero. a *= b is plain 0. Similarly for b = 0.
	if (is_small && small_val == 0) return *this; 
	if (b.is_small && b.small_val == 0) {         
		if (!is_small) limbs.~vector<uint32_t>(); 
		is_small = true;
		small_val = 0;
		is_negative = false;
		return *this;
	}

	bool final_sign = (this->is_negative != b.is_negative);

	if (is_small && b.is_small) {
		uint64_t high_product;	// _umul128 divides 128 bit product into a low_product(64 bit) and high_product(64 bit)
		uint64_t low_product = _umul128(small_val, b.small_val, &high_product);

		if (high_product == 0) {
			small_val = low_product;
			is_negative = final_sign;
			return *this;
		}
		else {
			new (&limbs) std::vector<uint32_t>();
			is_small = false;

			// PRE-ALLOCATE: Completely prevents the 3 heap reallocations.
			// The vector instantly acquires enough space for the maximum 128-bit result.
			// 128 bit product will always split into 4 32-bit chunks.
			limbs.reserve(4);

			limbs.push_back(static_cast<uint32_t>(low_product & 0xFFFFFFFF));	// lower 32 bit of low_product
			limbs.push_back(static_cast<uint32_t>(low_product >> 32));	// upper 32 bit of low_product
			limbs.push_back(static_cast<uint32_t>(high_product & 0xFFFFFFFF));	// lower 32 bit of high_product

			// higher 32 bit of high_product
			uint32_t highest_chunk = static_cast<uint32_t>(high_product >> 32);
			if (highest_chunk > 0) limbs.push_back(highest_chunk);

			is_negative = final_sign;
			return *this;
		}
	}

	// Prepare for Karatsuba. If we reached here, then one vector is small.
	if (is_small) this->transitionToLarge();

	std::vector<uint32_t> b_limbs_temp;
	const std::vector<uint32_t>* b_limbs_ptr = &b.limbs;	// If b is itself large, then borrow it's limbs.

	// If b is small, we cannot modify b, due to const. So, b_limbs_temp takes that 64 bit into two 32 bit chunks, and our b_limbs_ptr now points to this new limbs vector.
	if (b.is_small) {
		b_limbs_temp.push_back(static_cast<uint32_t>(b.small_val & 0xFFFFFFFF));
		if (b.small_val >> 32 > 0) b_limbs_temp.push_back(static_cast<uint32_t>(b.small_val >> 32));
		
		b_limbs_ptr = &b_limbs_temp;
	}

	std::vector<uint32_t> raw_product = BigIntMath::karatsubaCore(this->limbs, *b_limbs_ptr);

	// Same sign, positive, opposite sign, negative.
	this->is_negative = (this->is_negative != b.is_negative);

	this->limbs = std::move(raw_product);
	return *this;
}

BigInt& BigInt::operator<<=(size_t shift_amt) {
	if (shift_amt == 0) return *this;

	if (is_small) {
		if (small_val == 0) return *this;

		// Hardware-accelerated check: How much empty space is at the top?
		size_t leading_zeros = std::countl_zero(small_val);

		if (shift_amt <= leading_zeros) {
			// NO OVERFLOW: It fits perfectly inside the 64-bit Briefcase.
			// (If shift == 64, it means small_val is 0, which we handled above).
			small_val <<= shift_amt;
			return *this;
		}
		else {
			// OVERFLOW: The Briefcase bursts! We transform into a Warehouse, and let the code cascade down to Case 2 to finish the massive shift.
			this->transitionToLarge();
		}
	}

	size_t limb_shift = shift_amt >> 5;  // shift_amt / 32
	size_t bit_shift = shift_amt & 31;  // shift_amt % 32
	size_t old_size = limbs.size();

	// Capture the bits that are likely to fall off while Right Shifting, considering this limbs.size() is same as old.
	uint32_t final_bits = (bit_shift == 0) ? 0 : (limbs.back() >> (32 - bit_shift));
	size_t new_size = old_size + limb_shift + (final_bits > 0 ? 1 : 0);

	limbs.resize(new_size, 0); // Only one allocation, zero-filled at the end

	uint32_t carry = 0;
	for (size_t i = old_size; i-- > 0; ) {
		uint32_t val = limbs[i]; // This value, macros to limb_shift bucket ahead.

		// Look at the limb below us to get the bits that shift up into our territory
		uint32_t lower_val = (i > 0) ? limbs[i - 1] : 0;
		uint32_t carry_from_lower = (bit_shift == 0) ? 0 : (lower_val >> (32 - bit_shift));

		// We place the result directly into its final "Macro" destination.
		limbs[i + limb_shift] = (val << bit_shift) | carry_from_lower;
	}

	if (final_bits > 0) limbs[new_size - 1] = final_bits;

	// Since we moved everything "up", the first 'limb_shift' limbs are old data. We must zero them out.
	std::fill(limbs.begin(), limbs.begin() + limb_shift, 0);

	return *this;
}

BigInt& BigInt::operator>>=(size_t shift_amt) {
	if (shift_amt == 0) return *this;

	if (is_small) {
		if (shift_amt >= 64) small_val = 0;
		else small_val >>= shift_amt;

		if (small_val == 0) is_negative = false;
		return *this;
	}

	size_t limb_shift = shift_amt >> 5;  // shift_amt / 32
	size_t bit_shift = shift_amt & 31;  // shift_amt % 32

	if (limb_shift >= limbs.size()) {
		this->limbs.~vector<uint32_t>();
		this->is_small = true;
		this->small_val = 0;
		this->is_negative = false;
		return *this;
	}

	// For Macroscopic limb shift, you just delete lower limb_shift amount of limbs. Visualise limbs as a sequence of 32 bit blocks. LSB->MSB
	// If you shift this by 2 blocks right, (Right shift is MSB->LSB, so, for right shift in limbs, we push blocks towards limb[0]), limb[0], limb[1] fall off edge. limb[2] is new LSB.
	
	// For Microscopic bit_shift, say 15, you move from MSB limb, R-shift it, and lower 15 bits fall off. Collect them and store in carry.
	// Since you shifted by 15, whole sequence, limbs, gets shifted (towards limb[0]) by 15 bits.
	// The next lower limb to MSB limb, will also shift right by 15, leaving the top 15 bit slot open. This is where the carry of MSB limb (lower 15 bits) gets stored. Use OR operator.
	// This continues. By time we reach LSB limb, and shift it's value right, the lower 15 fall off. Let it fall off.
	
	size_t new_size = limbs.size() - limb_shift;
	
	for (size_t i = 0; i < new_size; i++) {
		// Current bucket holds data `limb_shift` blocks ahead.
		uint32_t current = limbs[i + limb_shift];

		// Now, we know this current value will have components inculcated from lower falling bits of higher neighbour.
		uint32_t higher_bits = 0;
		if (bit_shift > 0 && (i + limb_shift + 1 < limbs.size())) higher_bits = limbs[i + limb_shift + 1] << (32 - bit_shift);

		// This current value also shifts right by bit_shift. Just shift current_value by bit_shift, and OR the higher bits.
		limbs[i] = (current >> bit_shift) | higher_bits;
	}
	// We shrink the vector to the new size. This is O(1) since no memory moves.
	limbs.resize(new_size);
	// We might have turned the top limb into a 0. Normalise.
	this->normalize();
	return *this;
}

BigInt& BigInt::operator/=(const BigInt& b) {
	auto [Q, R] = this->divMod(b);
	*this = std::move(Q);
	return *this;
}

BigInt& BigInt::operator%=(const BigInt& b) {
	auto [Q, R] = this->divMod(b);
	*this = std::move(R);
	return *this;
}

std::string BigInt::toString() const {
	if (is_small && small_val == 0) return "0";

	if (is_small) {
		std::string res = std::to_string(small_val);
		return is_negative ? "-" + res : res;
	}

	BigInt temp = *this;
	temp.is_negative = false;

	std::string result;

	const uint32_t CHUNK_BASE = 1000000000;
	result.reserve(limbs.size() * 10 + 1);

	while (!(temp.is_small && temp.small_val == 0)) {
		uint32_t chunk = BigIntMath::divide_by_scalar64(temp, CHUNK_BASE);
		std::string chunk_str = std::to_string(chunk);

		bool is_zero = (temp.is_small && temp.small_val == 0);

		if (!is_zero) chunk_str.insert(chunk_str.begin(), 9 - chunk_str.length(), '0');

		std::reverse(chunk_str.begin(), chunk_str.end());
		result += chunk_str;
	}

	if (this->is_negative) result = "-" + result;
	std::reverse(result.begin(), result.end());
	return result;
}

bool operator<(const BigInt& a, const BigInt& b) {
	if (a.is_negative != b.is_negative) return a.is_negative > b.is_negative;

	int cmp = compareMagnitudes(a, b);
	if (a.is_negative) return cmp == -1;	// If both negative, then only way for b > a if raw magnitude of a > b, i.e, -1, and the only way for a > b if raw magnitude of b > a, i.e, +1. We are extracting b > a.
	return cmp == 1;
}

void additionCore(BigInt& a, const BigInt& b) {
	assert(a.is_negative == b.is_negative);

	// If a is smaller in size, increase it's size.
	if (a.limbs.size() < b.limbs.size()) a.limbs.resize(b.limbs.size(), 0);

	uint8_t carry = 0;	// Your carry can theoretically can only be 0 or 1.
	size_t i = 0;

	// We are guarenteed now, size(a) >= size(b)
	for (; i < b.limbs.size(); ++i) carry = _addcarry_u32(carry, a.limbs[i], b.limbs[i], &a.limbs[i]);

	// If 'b' is empty, but we might still have a carry to push through 'a'.
	// Again, zero branches inside the loop.
	for (; i < a.limbs.size() && carry; ++i) carry = _addcarry_u32(carry, a.limbs[i], 0, &a.limbs[i]);
	
	if (carry) a.limbs.push_back(carry);
}

void subtractionCore(const BigInt& a, BigInt& b) {
	// We assume, b > a.
	assert(compareMagnitudes(a, b) == 1);

	uint8_t borrow = 0;
	size_t i = 0;

	// THE OVERLAP LOOP: Subtracting 'a' from 'b'
	// Pure ALU speed. No if-statements, no signed 64-bit casting.
	for (; i < a.limbs.size(); ++i) borrow = _subborrow_u32(borrow, b.limbs[i], a.limbs[i], &b.limbs[i]);

	// THE RIPPLE LOOP: 'a' is empty, but we might still have a borrow to rip from 'b'
	// The loop instantly aborts when the borrow is resolved.
	for (; i < b.limbs.size() && borrow; ++i) borrow = _subborrow_u32(borrow, b.limbs[i], 0, &b.limbs[i]);

	// SVO DOWNGRADE TRIGGER
	// If we stripped away the highest chunks, shrink the vector (and return to SVO if small enough, which is lesser than 3 chunks)
	b.normalize();
}

int compareMagnitudes(const BigInt& a, const BigInt& b) {
	// 1 => b > a, -1 => a < b, 0 => a = b
	if (b.is_small && a.is_small) {
		if (b.small_val > a.small_val) return 1;
		if (b.small_val < a.small_val) return -1;
		if (b.small_val == a.small_val) return 0;
	}

	if (b.is_small && !a.is_small) return -1;
	if (!b.is_small && a.is_small) return 1;

	if (b.limbs.size() != a.limbs.size()) return b.limbs.size() > a.limbs.size() ? 1 : -1;

	for (int i = b.limbs.size() - 1; i >= 0; i--) {
		if (b.limbs[i] != a.limbs[i]) {
			bool larger = b.limbs[i] > a.limbs[i];
			return larger ? 1 : -1;
		}
	}

	return 0;
}

// **********************************************************  KARATSUBSA, O(N^1.585) Big Integer multiplier  ***************************************************************************

// Schoolbook multiplication algorithm, O(N^2)
std::vector<uint32_t> BigIntMath::multiplyCore(std::span<const uint32_t> a, std::span<const uint32_t> b) {
	// Pre-allocate the result vector with zeros
	std::vector<uint32_t> result(a.size() + b.size(), 0);

	// Do, b x a. Put b up and a down. So, for one digit of a, you multiply it with every digit of b. 
	for (size_t i = 0; i < a.size(); i++) {
		// If some digit in a is zero, the entire row will be zero, no effect on result vector. A micro-optimization.
		if (a[i] == 0) continue;

		uint32_t carry = 0; // Using uint32_t here!

		for (size_t j = 0; j < b.size(); j++) {
			// Note, we add numbers in same column, schoolbook method. This does the same. 
			// i + j is that column index. Draw one, 1234 x 32 and see.

			uint32_t high_prod;
			// Stealth Multiply: No CPU flags affected. Lower 32 bits are assigned to low_prod, upper to high_prod?
			uint32_t low_prod = _mulx_u32(a[i], b[j], &high_prod);

			// Two step. In that block (final step when you add all products), you add => product, low_product, carry from previous iteration. 
			// Add low_prod, capture its specific carry
			uint8_t c1 = _addcarry_u32(0, result[i + j], low_prod, &result[i + j]);

			// Add the previous column's carry, capture its specific carry
			uint8_t c2 = _addcarry_u32(0, result[i + j], carry, &result[i + j]);

			// Compute the next massive carry. (Mathematically guaranteed not to overflow a 32-bit integer)
			// Now, after multiplication, you have a value, you add carry and result[i + j], then you take upper 32 bits as carry in legacy code.
			// Here, we added carry and result[i + j] to lower 32 bits. If it overflows, then that is rippled to high_prod, as low_prod high_prod is one integer. 
			// Hence, new carry became high_prod + hw_carry.
			carry = high_prod + c1 + c2;;
		}
		result[i + b.size()] += carry;
	}

	// Manual normalize: strip off trailing zeros
	while (result.size() > 1 && result.back() == 0) result.pop_back();
	return result;
}

std::vector<uint32_t> BigIntMath::addSpans(std::span<const uint32_t> a, std::span<const uint32_t> b) {
	size_t maxSize = std::max(a.size(), b.size());

	std::vector<uint32_t> result;
	// RESERVING prevents ZERO heap re-allocation, very crucial.
	// Instead of passing this to constructor, as result(maxSize+1). push_back() is now O(1). For constructor method, push_back() does heap reallocation.
	// Constructor call, allocates that memory and fills them. push_back() will NOT override exisiting values, hence heap-reallocation.
	result.reserve(maxSize + 1);

	// Resize to build the chunks so the CPU intrinsic has valid memory addresses to write to.
	result.resize(maxSize);
	
	// Sort the spans to guarantee branchless loop unrolling
	std::span<const uint32_t> minSpan = (a.size() < b.size()) ? a : b;
	std::span<const uint32_t> maxSpan = (a.size() < b.size()) ? b : a;

	uint8_t carry = 0;
	size_t i = 0;

	// THE OVERLAP LOOP: Both spans have data here.
	for (; i < minSpan.size(); ++i) carry = _addcarry_u32(carry, minSpan[i], maxSpan[i], &result[i]);

	// THE RIPPLE LOOP: Only the larger span has data left.
	for (; i < maxSpan.size(); ++i) carry = _addcarry_u32(carry, maxSpan[i], 0, &result[i]);

	// THE BURST: Thanks to reserve(), this is a guaranteed O(1) operation.
	if (carry) result.push_back(carry);
	return result;
}

void BigIntMath::addVectorByOffset(std::vector<uint32_t>& result, const std::vector<uint32_t>& addend, size_t offset) {
	// We modify result, combine addend into this.
	// PRE-ALLOCATE: Guarantee the vector is large enough to hold the overlap.
	// This entirely prevents mid-loop memory reallocations.
	size_t minimum_required_size = offset + addend.size();
	if (result.size() < minimum_required_size) result.resize(minimum_required_size, 0);
	
	uint8_t carry = 0;
	size_t i = 0;

	// THE OVERLAP LOOP: Blast the addend into the result starting at the offset
	// Zero branches, zero casting, pure silicon speed.
	for (; i < addend.size(); ++i) carry = _addcarry_u32(carry, result[offset + i], addend[i], &result[offset + i]);
	
	// THE RIPPLE LOOP: Ripple the carry upward through the rest of the result vector
	size_t j = offset + addend.size();
	for (; j < result.size() && carry; ++j) carry = _addcarry_u32(carry, result[j], 0, &result[j]);
	
	// THE BURST: If we rippled past the absolute end of the pre-allocated space
	if (carry) result.push_back(carry);

	/*
	* This comment was for legacy code! Worth a read.
		Why if(carry) result.push_back(carry) fails? Because we are working at an offset. Suppose while entering middle vector, we generated a carry. 
		That carry will be added to NEXT slot of result, which is guarenteed to exist, you are entering Z1 in a result already containing Z0 (upper half) and Z1 (lower half).
		If you do result.push_back(carry), it will append it to end of result, at the end of result vector, beyond Z1. This is not possible, at max, we can have A + B elements only. Here we have A + B + 1 elements.
		Also, carry went to end of result, instead of NEXT slot of result.
	*/
}

// A vital optimization for calculating square, based on symmetry. Ponder a A2A1A0 type number square. 
/*
						 A2      A1      A0
		x                A2      A1      A0
		-----------------------------------
					   A0·A2   A0·A1   A0·A0   <-- Multiplying by A0 (Offset 0)
			   A1·A2   A1·A1   A1·A0           <-- Multiplying by A1 (Offset 1)
		A2·A2  A2·A1   A2·A0                   <-- Multiplying by A2 (Offset 2)
		-----------------------------------

		If we paint a result canvas, then,
		Index 0: A0B0
		Index 1: 2(A1A0)
		Index 2: 2(A0A2) + A1A1
		Index 3: 2(A2A1)
		Index 4: A2A2
*/
std::vector<uint32_t> BigIntMath::squareCore(std::span<const uint32_t> A) {
	if (A.empty()) return { 0 };
	std::vector<uint32_t> result(A.size() * 2, 0);

	// The Off-Diagonals (Upper Triangle). A0A1, A0A2 and so on. Note, that these products are dropped at indice i + j, (multiplication is AiAj). j begins from j + 1.
	for (size_t i = 0; i < A.size(); i++) {
		if (A[i] == 0) continue; // Micro-optimization

		uint32_t carry = 0;

		// Take care of overflow too.
		for (size_t j = i + 1; j < A.size(); j++) {
			uint32_t high_prod;
			uint32_t low_prod = _mulx_u32(A[i], A[j], &high_prod);

			uint8_t hw_carry = _addcarry_u32(0, result[i + j], low_prod, &result[i + j]);
			uint8_t c1 = _addcarry_u32(0, result[i + j], low_prod, &result[i + j]);
			uint8_t c2 = _addcarry_u32(0, result[i + j], carry, &result[i + j]);
			carry = high_prod + c1 + c2;
		}

		// No push_back needed, A.size() * 2 guarantees this memory exists
		result[i + A.size()] = carry;
	}

	// Multiply the result canvas by 2
	// We add result[i] to itself, this is multiply by 2, shift_carry is rippled further.
	uint32_t shift_carry = 0;
	for (size_t i = 0; i < result.size(); i++) shift_carry = _addcarry_u32(shift_carry, result[i], result[i], &result[i]);

	// The Diagonals (The Squares). Odd indices, will never recieve a diagonal element. Even indices recieve, and element multiplied are n/2 th digit. Look, index 2 has A1A1.
	for (size_t i = 0; i < A.size(); i++) {
		uint32_t high_square;
		uint32_t low_square = _mulx_u32(A[i], A[i], &high_square);

		// Add the low half to 2*i
		uint8_t hw_carry = _addcarry_u32(0, result[2 * i], low_square, &result[2 * i]);

		// Add the high half (plus the carry from the low half) to 2*i + 1
		hw_carry = _addcarry_u32(hw_carry, result[2 * i + 1], high_square, &result[2 * i + 1]);

		// Ripple loop, propogate carry_2 into further limbs.
		// This loop only runs when if the odd slot mathematically overflows. A key optimization.
		size_t ripple_idx = 2 * i + 2;
		while (hw_carry > 0) {
			hw_carry = _addcarry_u32(hw_carry, result[ripple_idx], 0, &result[ripple_idx]);
			ripple_idx++;
		}
	}

	while (result.size() > 1 && result.back() == 0) result.pop_back();
	return result;
}

// Assume, target > sub. We perform target - sub, and this value is gone to target. Same as subtractionCore.
void BigIntMath::subVectorsInPlace(std::vector<uint32_t>& target, const std::vector<uint32_t>& sub) {
	uint8_t borrow = 0;
	size_t i = 0;

	for (; i < sub.size(); ++i) borrow = _subborrow_u32(borrow, target[i], sub[i], &target[i]);

	// THE RIPPLE LOOP: 'sub' is empty, ripple the borrow through 'target'.
	// The && borrow condition guarantees the loop instantly aborts when the math is done.
	for (; i < target.size() && borrow; ++i) borrow = _subborrow_u32(borrow, target[i], 0, &target[i]);

	// Manual normalize: strip off trailing zeros
	// (Crucial for Karatsuba to prevent vector bloat!)
	while (target.size() > 1 && target.back() == 0) target.pop_back();
}

std::vector<uint32_t> BigIntMath::karatsubaCore(std::span<const uint32_t> A, std::span<const uint32_t> B) {
	// Karatsuba is slower than schoolbook multiplication if number of limbs <= 64.
	if (A.size() <= KARATSUBA_THRESHOLD || B.size() <= KARATSUBA_THRESHOLD) {
		if (std::ranges::equal(A, B)) return squareCore(A);
		return multiplyCore(A, B);
	}

	// Split point, it will be the mid point of that value, having more limbs.
	size_t mid = std::max(A.size(), B.size()) / 2;

	size_t a_mid = std::min(A.size(), mid);
	size_t b_mid = std::min(B.size(), mid);

	std::span<const uint32_t> A_LOW = A.subspan(0, a_mid);
	std::span<const uint32_t> A_HIGH = A.subspan(a_mid);

	std::span<const uint32_t> B_LOW = B.subspan(0, b_mid);
	std::span<const uint32_t> B_HIGH = B.subspan(b_mid);

	// We need A_HIGH * B_HIGH, A_LOW * B_LOW, (A_HIGH + A_LOW) * (B_HIGH + B_LOW)S
	std::vector<uint32_t> Z0 = karatsubaCore(A_HIGH, B_HIGH);
	std::vector<uint32_t> Z2 = karatsubaCore(A_LOW, B_LOW);

	std::vector<uint32_t> sum_A = addSpans(A_HIGH, A_LOW);
	std::vector<uint32_t> sum_B = addSpans(B_HIGH, B_LOW);

	std::vector<uint32_t> Z1 = karatsubaCore(sum_A, sum_B);

	// Compute Z1 - Z0 - Z2, to get A_LOW * B_HIGH + A_HIGH * B_LOW. GUARENTEED, Z1 > Z0 + Z2.
	subVectorsInPlace(Z1, Z0);
	subVectorsInPlace(Z1, Z2);

	// Product of A and B = Z0 * Base ^ 2(mid) + Z1 * Base ^ mid + Z0.
	std::vector<uint32_t> result(A.size() + B.size(), 0);
	addVectorByOffset(result, Z2, 0);
	addVectorByOffset(result, Z0, mid * 2);
	addVectorByOffset(result, Z1, mid);

	return result;
}

// ******************************************************************************************************************************************************

uint64_t BigIntMath::divide_by_scalar64(BigInt& dividend, uint64_t divisor) {
	if (divisor == 0) throw std::domain_error("BigInt: Division by zero");

	if (dividend.is_small) {
		uint64_t remainder = dividend.small_val % divisor;
		dividend.small_val /= divisor;
		if (dividend.small_val == 0) dividend.is_negative = false;
		return remainder;
	}

	uint64_t remainder = 0;
	for (ptrdiff_t i = dividend.limbs.size() - 1; i >= 0; i--) {
		// Construct the 128-bit value by combining the current limb and the remainder
		uint64_t high = remainder >> 32;
		uint64_t low = (remainder << 32) | dividend.limbs[i];

		uint64_t next_remainder;
		uint64_t quotient = _udiv128(high, low, divisor, &next_remainder);

		// Because limbs[i] is 32-bit, the quotient for this exact operation will mathematically ALWAYS fit inside 32 bits. It is safe to cast.
		dividend.limbs[i] = static_cast<uint32_t>(quotient);

		remainder = next_remainder;
	}

	dividend.normalize();
	return remainder;
}


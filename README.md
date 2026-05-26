# MSVC BigInt Engine (v0.1.0-beta)

A deterministic, high-performance arbitrary-precision integer library written in C++, specifically optimized for the MSVC compiler. 

Unlike standard competitive programming templates that rely on naive $O(N^2)$ loops and heavy heap allocations, this library is engineered for silicon-level execution. It bypasses standard C++ arithmetic operators to interface directly with CPU hardware intrinsics, ensuring maximum ALU efficiency and zero-branching overhead where possible.

## ⚡ Core Architecture

* **Base $2^{32}$ Storage:** Limbs are stored in a `std::vector<uint32_t>`, perfectly aligned for 64-bit hardware multiplication and division windows.
* **Small Value Optimization (SVO):** Numbers $\le 2^{64}-1$ completely bypass the heap. The object dynamically transitions between a stack-allocated `uint64_t` and a heap-allocated vector depending on normalization and overflow states, preventing devastating memory allocation bottlenecks during rapid scalar math.
* **Hardware Intrinsics:** Built entirely on `<intrin.h>`. Utilizes `_addcarry_u32`, `_subborrow_u32`, `_mulx_u32`, and `_umul128` to catch hardware flags directly, avoiding the need for synthetic boolean carry checks.

## 🧮 Mathematical Engines

### Multiplication
Dynamically scales based on operand magnitude:
* **Schoolbook (`multiplyCore`):** $O(N^2)$ implementation for small vectors.
* **Symmetrical Squaring (`squareCore`):** Highly optimized $A \times A$ engine that computes off-diagonals once and bit-shifts, cutting CPU cycles in half.
* **Karatsuba Algorithm (`karatsubaCore`):** Recursive divide-and-conquer $O(N^{1.585})$ algorithm for massive numbers, utilizing in-place pointer swapping and reserved memory offsets to prevent vector bloat.

### Division & Base Conversion
* **Sliding Window Scalar Division:** Divides a massive array by a 64-bit scalar in $O(N)$ linear time using a 96-bit mathematical window fed into the `_udiv128` hardware intrinsic.
* **Chunked String Conversion:** Converts Base $2^{32}$ binaries to Base 10 decimal strings by extracting 9 decimal digits per sweep (dividing by $10^9$), drastically reducing the $O(N^2)$ memory-shift penalty.

## 🚧 Roadmap & Known Limitations

Currently in beta. The following features are in active development:
- [ ] **Knuth's Algorithm D:** Replacing the volatile Newton-Raphson division prototype with a deterministic $O(N^2)$ Long Division engine for multi-limb BigInt-by-BigInt division.
- [ ] **Bitwise Operators:** `&`, `|`, `^`, `~` for cryptographic and low-level logical applications.
- [ ] **Modular Exponentiation:** $A^B \pmod C$ for RSA logic.
- [ ] **I/O Stream Overloading:** Native `operator<<` and `operator>>` support.

## ⚙️ Compilation Note
This library is strictly coupled to the **MSVC compiler** due to the heavy reliance on Windows-specific hardware intrinsics. It will not compile on GCC or Clang without replacing the intrinsic calls with `__int128_t` equivalents.
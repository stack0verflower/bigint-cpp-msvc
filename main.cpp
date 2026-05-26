#include <iostream>
#include <vector>
#include <iomanip>
#include <cassert>
#include <stdexcept>
#include "include/bigint.h"

int main() {
    BigInt a("123456789012345678901234567890");
    BigInt b("987654321098765432109876543210");

    BigInt c = a * b;

    std::cout << "A * B = " << c.toString() << std::endl;
    return 0;
}
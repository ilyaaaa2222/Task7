#include "nbody.hpp"

#include <exception>
#include <iomanip>
#include <iostream>
#include <limits>

int main() {
    // В первой строке N и dt, далее N строк вида x y vx vy m.
    int count;
    double dt;
    if (!(std::cin >> count >> dt) || count < 0) {
        std::cerr << "Ожидаются неотрицательное число тел N и шаг времени dt.\n";
        return 1;
    }

    try {
        std::vector<nbody::Body> bodies(count);
        for (auto& b : bodies) {
            if (!(std::cin >> b.x >> b.y >> b.vx >> b.vy >> b.m)) {
                std::cerr << "Для каждого тела требуются пять чисел: x y vx vy m.\n";
                return 1;
            }
        }

        const auto next = nbody::step(bodies, dt);
        std::cout << std::setprecision(std::numeric_limits<double>::max_digits10);
        for (const auto& b : next) {
            std::cout << b.x << ' ' << b.y << ' ' << b.vx << ' '
                      << b.vy << ' ' << b.m << '\n';
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}

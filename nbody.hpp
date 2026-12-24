#pragma once

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace nbody {

struct Body {
    double x, y;
    double vx, vy;
    double m;
};

namespace detail {

struct Acceleration {
    double x, y;
};

inline std::vector<Acceleration> accelerations(const std::vector<Body>& bodies) {
    constexpr double G = 6.67430e-11;  // м³/(кг·с²)
    std::vector<Acceleration> result(bodies.size());
    bool collision = false;

    // Поток суммирует вклады всех остальных тел и записывает только result[i].
    #pragma omp parallel for schedule(static) reduction(||:collision)
    for (std::size_t i = 0; i < bodies.size(); ++i) {
        Acceleration a{0.0, 0.0};
        for (std::size_t j = 0; j < bodies.size(); ++j) {
            if (i == j) continue;

            const double dx = bodies[j].x - bodies[i].x;
            const double dy = bodies[j].y - bodies[i].y;
            const double r = std::hypot(dx, dy);
            if (r == 0.0) {
                collision = true;
                continue;
            }

            const double magnitude = G * bodies[j].m / r / r;
            a.x += magnitude * (dx / r);
            a.y += magnitude * (dy / r);
        }
        result[i] = a;
    }

    if (collision) {
        throw std::domain_error("Координаты двух тел совпали. Сила притяжения не определена.");
    }
    return result;
}

}  // namespace detail

// Один шаг скоростного метода Верле. Координаты в метрах, время в секундах, масса в кг.
inline std::vector<Body> step(const std::vector<Body>& bodies, double dt) {
    if (!std::isfinite(dt)) {
        throw std::invalid_argument("Шаг времени должен быть конечным числом.");
    }
    for (const Body& b : bodies) {
        if (!std::isfinite(b.x) || !std::isfinite(b.y) ||
            !std::isfinite(b.vx) || !std::isfinite(b.vy) ||
            !std::isfinite(b.m) || b.m <= 0.0) {
            throw std::invalid_argument("Параметры тела должны быть конечными, а масса положительной.");
        }
    }

    std::vector<Body> next = bodies;
    const auto initial = detail::accelerations(bodies);
    const double half_dt = 0.5 * dt;
    for (std::size_t i = 0; i < next.size(); ++i) {
        // Скорость на середине шага определяет смещение за весь шаг.
        next[i].vx += half_dt * initial[i].x;
        next[i].vy += half_dt * initial[i].y;
        next[i].x += dt * next[i].vx;
        next[i].y += dt * next[i].vy;
    }

    const auto final_acc = detail::accelerations(next);
    for (std::size_t i = 0; i < next.size(); ++i) {
        next[i].vx += half_dt * final_acc[i].x;
        next[i].vy += half_dt * final_acc[i].y;
    }
    return next;
}

}  // namespace nbody

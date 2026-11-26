#ifndef RADIUS_SYSTEMATICS_H
#define RADIUS_SYSTEMATICS_H
#include <algorithm>
#include <array>
#include <cmath>

// One source with two settings. Preserve the sign of their shifts from nominal.
inline void systematicShift(double center, double first, double second, bool useLarger,
                            double& down, double& up)
{
    double a = first - center, b = second - center;
    if ((a >= 0.) == (b >= 0.)) {
        double shift = useLarger ? (std::abs(a) >= std::abs(b) ? a : b) : (a + b) / 2.;
        down = std::max(0., -shift);
        up = std::max(0., shift);
    } else {
        down = -std::min(a, b);
        up = std::max(a, b);
    }
}

// Nominal squared-radius difference followed by the two settings of each source.
inline void differenceBand(const std::array<double, 7>& difference, bool useLarger,
                           double& down, double& up)
{
    down = up = 0.;
    for (int i = 1; i < 7; i += 2) {
        double sourceDown, sourceUp;
        systematicShift(difference[0], difference[i], difference[i+1], useLarger, sourceDown, sourceUp);
        down = std::hypot(down, sourceDown);
        up = std::hypot(up, sourceUp);
    }
}
#endif

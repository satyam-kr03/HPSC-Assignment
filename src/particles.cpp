#include "particles.h"

#include <algorithm>
#include <cmath>
#include <random>
#include <stdexcept>

void initialize_particles(ParticleSystem &particles, const SimParams &params, int N, unsigned seed)
{
    if (N <= 0)
    {
        throw std::invalid_argument("N must be positive");
    }

    particles.N = N;
    particles.x.assign(N, 0.0);
    particles.y.assign(N, 0.0);
    particles.z.assign(N, 0.0);
    particles.vx.assign(N, 0.0);
    particles.vy.assign(N, 0.0);
    particles.vz.assign(N, 0.0);
    particles.fx.assign(N, 0.0);
    particles.fy.assign(N, 0.0);
    particles.fz.assign(N, 0.0);
    particles.mass.assign(N, params.uniform_mass);
    particles.radius.assign(N, params.uniform_radius);

    const int n_side = static_cast<int>(std::ceil(std::cbrt(static_cast<double>(N))));
    const double spacing = std::min({params.Lx, params.Ly, params.Lz}) / static_cast<double>(n_side + 1);
    const double min_spacing = 2.0 * params.uniform_radius;
    if (spacing <= min_spacing)
    {
        throw std::runtime_error("Box too small for requested N and particle radius (spacing <= 2R)");
    }

    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> jitter(-0.05 * params.uniform_radius, 0.05 * params.uniform_radius);

    int idx = 0;
    for (int ix = 0; ix < n_side && idx < N; ++ix)
    {
        for (int iy = 0; iy < n_side && idx < N; ++iy)
        {
            for (int iz = 0; iz < n_side && idx < N; ++iz)
            {
                particles.x[idx] = (ix + 1) * spacing + jitter(rng);
                particles.y[idx] = (iy + 1) * spacing + jitter(rng);
                particles.z[idx] = (iz + 1) * spacing + jitter(rng);

                particles.x[idx] = std::clamp(particles.x[idx], params.uniform_radius, params.Lx - params.uniform_radius);
                particles.y[idx] = std::clamp(particles.y[idx], params.uniform_radius, params.Ly - params.uniform_radius);
                particles.z[idx] = std::clamp(particles.z[idx], params.uniform_radius, params.Lz - params.uniform_radius);
                ++idx;
            }
        }
    }
}

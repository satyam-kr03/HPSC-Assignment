#include "../src/forces.h"
#include "../src/integrator.h"
#include "../src/particles.h"

#include <cmath>
#include <iostream>

int main()
{
    SimParams params;
    params.dt = 1e-4;
    params.t_end = 0.1;
    params.n_steps = static_cast<int>(params.t_end / params.dt);
    params.gx = 0.0;
    params.gy = 0.0;
    params.gz = 0.0;

    ParticleSystem p;
    p.N = 1;
    p.x = {0.1};
    p.y = {0.2};
    p.z = {0.3};
    p.vx = {1.0};
    p.vy = {0.5};
    p.vz = {0.2};
    p.fx = {0.0};
    p.fy = {0.0};
    p.fz = {0.0};
    p.mass = {1.0};
    p.radius = {0.02};

    const double x0 = p.x[0], y0 = p.y[0], z0 = p.z[0];
    const double vx0 = p.vx[0], vy0 = p.vy[0], vz0 = p.vz[0];

    for (int s = 0; s < params.n_steps; ++s)
    {
        zero_forces(p);
        integrate_particles(p, params);
    }

    const double t = params.n_steps * params.dt;
    const double ex = x0 + vx0 * t;
    const double ey = y0 + vy0 * t;
    const double ez = z0 + vz0 * t;

    auto near = [](double a, double b)
    { return std::abs(a - b) < 1e-12; };

    if (!near(p.x[0], ex) || !near(p.y[0], ey) || !near(p.z[0], ez))
    {
        std::cerr << "Position mismatch\n";
        return 1;
    }
    if (!near(p.vx[0], vx0) || !near(p.vy[0], vy0) || !near(p.vz[0], vz0))
    {
        std::cerr << "Velocity drift detected\n";
        return 1;
    }

    std::cout << "test_const_velocity: PASS\n";
    return 0;
}

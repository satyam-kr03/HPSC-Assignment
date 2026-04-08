#include "../src/forces.h"
#include "../src/integrator.h"
#include "../src/particles.h"

#include <cmath>
#include <iostream>

static ParticleSystem one_particle(double z0, double vz0 = 0.0)
{
    ParticleSystem p;
    p.N = 1;
    p.x = {0.5};
    p.y = {0.5};
    p.z = {z0};
    p.vx = {0.0};
    p.vy = {0.0};
    p.vz = {vz0};
    p.fx = {0.0};
    p.fy = {0.0};
    p.fz = {0.0};
    p.mass = {1.0};
    p.radius = {0.02};
    return p;
}

static double run_and_error(double dt, double t_end)
{
    SimParams params;
    params.Lx = 10.0;
    params.Ly = 10.0;
    params.Lz = 10.0;
    params.dt = dt;
    params.t_end = t_end;
    params.n_steps = static_cast<int>(t_end / dt);
    params.gx = 0.0;
    params.gy = 0.0;
    params.gz = -9.81;

    ParticleSystem p = one_particle(5.0, 0.0);
    double t = 0.0;
    for (int s = 0; s < params.n_steps; ++s)
    {
        zero_forces(p);
        add_gravity(p, params);
        integrate_particles(p, params);
        t += dt;
    }

    const double z_ana = 5.0 + 0.5 * params.gz * t * t;
    return std::abs(p.z[0] - z_ana);
}

int main()
{
    const double t_end = 0.1;
    const double err_fine = run_and_error(1e-5, t_end);
    if (err_fine > 1e-5)
    {
        std::cerr << "Freefall absolute error too large: " << err_fine << "\n";
        return 1;
    }

    const double e1 = run_and_error(1e-3, t_end);
    const double e2 = run_and_error(5e-4, t_end);
    const double e3 = run_and_error(2.5e-4, t_end);
    if (!(e1 > e2 && e2 > e3))
    {
        std::cerr << "Freefall convergence monotonicity failed: " << e1 << ", " << e2 << ", " << e3 << "\n";
        return 1;
    }

    std::cout << "test_freefall: PASS\n";
    return 0;
}

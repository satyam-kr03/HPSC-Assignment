#include "../src/forces.h"
#include "../src/integrator.h"
#include "../src/particles.h"

#include <cmath>
#include <iostream>
#include <vector>

int main()
{
    SimParams params;
    params.Lx = 1.0;
    params.Ly = 1.0;
    params.Lz = 1.0;
    params.kn = 1e8;
    params.gamma_n = 500.0;
    params.gx = 0.0;
    params.gy = 0.0;
    params.gz = -9.81;
    params.dt = 1e-5;
    params.t_end = 1.2;
    params.n_steps = static_cast<int>(params.t_end / params.dt);

    ParticleSystem p;
    p.N = 1;
    p.x = {0.5};
    p.y = {0.5};
    p.z = {0.5};
    p.vx = {0.0};
    p.vy = {0.0};
    p.vz = {0.0};
    p.fx = {0.0};
    p.fy = {0.0};
    p.fz = {0.0};
    p.mass = {1.0};
    p.radius = {0.02};

    double max_penetration = 0.0;
    std::vector<double> peaks;
    double prev_vz = p.vz[0];

    for (int s = 0; s < params.n_steps; ++s)
    {
        zero_forces(p);
        add_gravity(p, params);
        compute_wall_contacts(p, params);
        integrate_particles(p, params);

        const double penetration = std::max(0.0, p.radius[0] - p.z[0]);
        if (penetration > max_penetration)
        {
            max_penetration = penetration;
        }

        const bool turning_down = (prev_vz > 0.0 && p.vz[0] <= 0.0);
        if (turning_down)
        {
            peaks.push_back(p.z[0]);
        }
        prev_vz = p.vz[0];
    }

    if (max_penetration > 0.02 * p.radius[0])
    {
        std::cerr << "Excess wall penetration: " << max_penetration << "\n";
        return 1;
    }

    for (std::size_t i = 1; i < peaks.size(); ++i)
    {
        if (peaks[i] > peaks[i - 1] + 1e-6)
        {
            std::cerr << "Rebound height did not decay monotonically\n";
            return 1;
        }
    }

    std::cout << "test_bounce: PASS\n";
    return 0;
}

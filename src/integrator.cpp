#include "integrator.h"

void integrate_particles(ParticleSystem &particles, const SimParams &params)
{
    const int N = particles.N;
    const double dt = params.dt;

#ifdef _OPENMP
#pragma omp parallel for if (N > 200)
#endif
    for (int i = 0; i < N; ++i)
    {
        particles.vx[i] += dt * particles.fx[i] / particles.mass[i];
        particles.vy[i] += dt * particles.fy[i] / particles.mass[i];
        particles.vz[i] += dt * particles.fz[i] / particles.mass[i];

        particles.x[i] += dt * particles.vx[i];
        particles.y[i] += dt * particles.vy[i];
        particles.z[i] += dt * particles.vz[i];
    }
}

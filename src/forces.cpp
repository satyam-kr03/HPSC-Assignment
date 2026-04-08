#include "forces.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

void zero_forces(ParticleSystem &particles)
{
    const int N = particles.N;
#ifdef _OPENMP
#pragma omp parallel for if (N > 200)
#endif
    for (int i = 0; i < N; ++i)
    {
        particles.fx[i] = 0.0;
        particles.fy[i] = 0.0;
        particles.fz[i] = 0.0;
    }
}

void add_gravity(ParticleSystem &particles, const SimParams &params)
{
    const int N = particles.N;
#ifdef _OPENMP
#pragma omp parallel for if (N > 200)
#endif
    for (int i = 0; i < N; ++i)
    {
        particles.fx[i] += particles.mass[i] * params.gx;
        particles.fy[i] += particles.mass[i] * params.gy;
        particles.fz[i] += particles.mass[i] * params.gz;
    }
}

static inline bool contact_force_pair(const ParticleSystem &particles,
                                      const SimParams &params,
                                      int i,
                                      int j,
                                      double &Fx,
                                      double &Fy,
                                      double &Fz)
{
    const double dx = particles.x[j] - particles.x[i];
    const double dy = particles.y[j] - particles.y[i];
    const double dz = particles.z[j] - particles.z[i];
    const double d2 = dx * dx + dy * dy + dz * dz;
    if (d2 <= 1e-30)
    {
        Fx = Fy = Fz = 0.0;
        return false;
    }

    const double d = std::sqrt(d2);
    const double overlap = particles.radius[i] + particles.radius[j] - d;
    if (overlap <= 0.0)
    {
        Fx = Fy = Fz = 0.0;
        return false;
    }

    const double nx = dx / d;
    const double ny = dy / d;
    const double nz = dz / d;

    const double dvx = particles.vx[j] - particles.vx[i];
    const double dvy = particles.vy[j] - particles.vy[i];
    const double dvz = particles.vz[j] - particles.vz[i];
    const double vn = dvx * nx + dvy * ny + dvz * nz;

    const double Fn = std::max(0.0, params.kn * overlap - params.gamma_n * vn);
    Fx = Fn * nx;
    Fy = Fn * ny;
    Fz = Fn * nz;
    return true;
}

namespace
{
    struct UniformGrid
    {
        int nx = 1;
        int ny = 1;
        int nz = 1;
        int n_cells = 1;
        double inv_h = 1.0;

        std::vector<int> head;
        std::vector<int> next;
    };

    inline int clamp_index(int idx, int n)
    {
        return std::max(0, std::min(idx, n - 1));
    }

    UniformGrid build_uniform_grid(const ParticleSystem &particles, const SimParams &params)
    {
        UniformGrid grid;
        const int N = particles.N;

        double max_radius = 0.0;
        for (int i = 0; i < N; ++i)
        {
            max_radius = std::max(max_radius, particles.radius[i]);
        }
        const double h = std::max(2.0 * max_radius, 1e-12);
        grid.inv_h = 1.0 / h;

        grid.nx = std::max(1, static_cast<int>(std::floor(params.Lx / h)));
        grid.ny = std::max(1, static_cast<int>(std::floor(params.Ly / h)));
        grid.nz = std::max(1, static_cast<int>(std::floor(params.Lz / h)));

        grid.n_cells = grid.nx * grid.ny * grid.nz;
        grid.head.assign(grid.n_cells, -1);
        grid.next.assign(N, -1);

        auto cell_id = [&](int cx, int cy, int cz)
        {
            return (cz * grid.ny + cy) * grid.nx + cx;
        };

        for (int i = 0; i < N; ++i)
        {
            const int cx = clamp_index(static_cast<int>(particles.x[i] * grid.inv_h), grid.nx);
            const int cy = clamp_index(static_cast<int>(particles.y[i] * grid.inv_h), grid.ny);
            const int cz = clamp_index(static_cast<int>(particles.z[i] * grid.inv_h), grid.nz);
            const int c = cell_id(cx, cy, cz);
            grid.next[i] = grid.head[c];
            grid.head[c] = i;
        }

        return grid;
    }

    inline void apply_pair_force(ParticleSystem &particles, int i, int j, double Fx, double Fy, double Fz)
    {
        particles.fx[i] += Fx;
        particles.fy[i] += Fy;
        particles.fz[i] += Fz;
        particles.fx[j] -= Fx;
        particles.fy[j] -= Fy;
        particles.fz[j] -= Fz;
    }
} // namespace

ContactStats compute_particle_contacts_serial_stats(ParticleSystem &particles,
                                                    const SimParams &params,
                                                    ContactSearchMethod method)
{
    const int N = particles.N;
    ContactStats stats;

    if (method == ContactSearchMethod::BruteForce)
    {
        for (int i = 0; i < N; ++i)
        {
            for (int j = i + 1; j < N; ++j)
            {
                ++stats.candidate_pairs;

                double Fx = 0.0;
                double Fy = 0.0;
                double Fz = 0.0;
                if (!contact_force_pair(particles, params, i, j, Fx, Fy, Fz))
                {
                    continue;
                }
                apply_pair_force(particles, i, j, Fx, Fy, Fz);
                ++stats.contacts;
            }
        }
        return stats;
    }

    const UniformGrid grid = build_uniform_grid(particles, params);
    auto cell_coords = [&](int cell)
    {
        const int cx = cell % grid.nx;
        const int cy = (cell / grid.nx) % grid.ny;
        const int cz = cell / (grid.nx * grid.ny);
        return std::array<int, 3>{cx, cy, cz};
    };
    auto cell_id = [&](int cx, int cy, int cz)
    {
        return (cz * grid.ny + cy) * grid.nx + cx;
    };

    for (int c = 0; c < grid.n_cells; ++c)
    {
        const auto coord = cell_coords(c);
        const int cx = coord[0];
        const int cy = coord[1];
        const int cz = coord[2];

        for (int i = grid.head[c]; i != -1; i = grid.next[i])
        {
            for (int j = grid.next[i]; j != -1; j = grid.next[j])
            {
                ++stats.candidate_pairs;
                double Fx = 0.0;
                double Fy = 0.0;
                double Fz = 0.0;
                if (!contact_force_pair(particles, params, i, j, Fx, Fy, Fz))
                {
                    continue;
                }
                apply_pair_force(particles, i, j, Fx, Fy, Fz);
                ++stats.contacts;
            }

            for (int dz = -1; dz <= 1; ++dz)
            {
                for (int dy = -1; dy <= 1; ++dy)
                {
                    for (int dx = -1; dx <= 1; ++dx)
                    {
                        if (dx == 0 && dy == 0 && dz == 0)
                        {
                            continue;
                        }
                        const int ncx = cx + dx;
                        const int ncy = cy + dy;
                        const int ncz = cz + dz;
                        if (ncx < 0 || ncx >= grid.nx ||
                            ncy < 0 || ncy >= grid.ny ||
                            ncz < 0 || ncz >= grid.nz)
                        {
                            continue;
                        }

                        const int nc = cell_id(ncx, ncy, ncz);
                        if (nc <= c)
                        {
                            continue;
                        }
                        for (int j = grid.head[nc]; j != -1; j = grid.next[j])
                        {
                            ++stats.candidate_pairs;
                            double Fx = 0.0;
                            double Fy = 0.0;
                            double Fz = 0.0;
                            if (!contact_force_pair(particles, params, i, j, Fx, Fy, Fz))
                            {
                                continue;
                            }
                            apply_pair_force(particles, i, j, Fx, Fy, Fz);
                            ++stats.contacts;
                        }
                    }
                }
            }
        }
    }

    return stats;
}

long long compute_particle_contacts_serial(ParticleSystem &particles,
                                           const SimParams &params,
                                           ContactSearchMethod method)
{
    return compute_particle_contacts_serial_stats(particles, params, method).contacts;
}

ContactStats compute_particle_contacts_parallel_private_stats(ParticleSystem &particles,
                                                              const SimParams &params,
                                                              ContactSearchMethod method,
                                                              int chunk_size)
{
#ifndef _OPENMP
    (void)chunk_size;
    return compute_particle_contacts_serial_stats(particles, params, method);
#else
    const int N = particles.N;
    const int nthreads = omp_get_max_threads();
    std::vector<std::vector<double>> fx_priv(nthreads, std::vector<double>(N, 0.0));
    std::vector<std::vector<double>> fy_priv(nthreads, std::vector<double>(N, 0.0));
    std::vector<std::vector<double>> fz_priv(nthreads, std::vector<double>(N, 0.0));
    const UniformGrid grid = (method == ContactSearchMethod::Grid) ? build_uniform_grid(particles, params) : UniformGrid{};

    long long contacts = 0;
    long long candidate_pairs = 0;

#pragma omp parallel
    {
        const int tid = omp_get_thread_num();

        if (method == ContactSearchMethod::BruteForce)
        {
#pragma omp for schedule(dynamic, chunk_size) reduction(+ : contacts, candidate_pairs)
            for (int i = 0; i < N; ++i)
            {
                for (int j = i + 1; j < N; ++j)
                {
                    ++candidate_pairs;

                    double Fx = 0.0;
                    double Fy = 0.0;
                    double Fz = 0.0;
                    if (!contact_force_pair(particles, params, i, j, Fx, Fy, Fz))
                    {
                        continue;
                    }
                    fx_priv[tid][i] += Fx;
                    fy_priv[tid][i] += Fy;
                    fz_priv[tid][i] += Fz;
                    fx_priv[tid][j] -= Fx;
                    fy_priv[tid][j] -= Fy;
                    fz_priv[tid][j] -= Fz;
                    ++contacts;
                }
            }
        }
        else
        {
            auto cell_coords = [&](int cell)
            {
                const int cx = cell % grid.nx;
                const int cy = (cell / grid.nx) % grid.ny;
                const int cz = cell / (grid.nx * grid.ny);
                return std::array<int, 3>{cx, cy, cz};
            };
            auto cell_id = [&](int cx, int cy, int cz)
            {
                return (cz * grid.ny + cy) * grid.nx + cx;
            };

#pragma omp for schedule(dynamic, chunk_size) reduction(+ : contacts, candidate_pairs)
            for (int c = 0; c < grid.n_cells; ++c)
            {
                const auto coord = cell_coords(c);
                const int cx = coord[0];
                const int cy = coord[1];
                const int cz = coord[2];

                for (int i = grid.head[c]; i != -1; i = grid.next[i])
                {
                    for (int j = grid.next[i]; j != -1; j = grid.next[j])
                    {
                        ++candidate_pairs;

                        double Fx = 0.0;
                        double Fy = 0.0;
                        double Fz = 0.0;
                        if (!contact_force_pair(particles, params, i, j, Fx, Fy, Fz))
                        {
                            continue;
                        }

                        fx_priv[tid][i] += Fx;
                        fy_priv[tid][i] += Fy;
                        fz_priv[tid][i] += Fz;
                        fx_priv[tid][j] -= Fx;
                        fy_priv[tid][j] -= Fy;
                        fz_priv[tid][j] -= Fz;
                        ++contacts;
                    }

                    for (int dz = -1; dz <= 1; ++dz)
                    {
                        for (int dy = -1; dy <= 1; ++dy)
                        {
                            for (int dx = -1; dx <= 1; ++dx)
                            {
                                if (dx == 0 && dy == 0 && dz == 0)
                                {
                                    continue;
                                }
                                const int ncx = cx + dx;
                                const int ncy = cy + dy;
                                const int ncz = cz + dz;
                                if (ncx < 0 || ncx >= grid.nx ||
                                    ncy < 0 || ncy >= grid.ny ||
                                    ncz < 0 || ncz >= grid.nz)
                                {
                                    continue;
                                }

                                const int nc = cell_id(ncx, ncy, ncz);
                                if (nc <= c)
                                {
                                    continue;
                                }
                                for (int j = grid.head[nc]; j != -1; j = grid.next[j])
                                {
                                    ++candidate_pairs;
                                    double Fx = 0.0;
                                    double Fy = 0.0;
                                    double Fz = 0.0;
                                    if (!contact_force_pair(particles, params, i, j, Fx, Fy, Fz))
                                    {
                                        continue;
                                    }
                                    fx_priv[tid][i] += Fx;
                                    fy_priv[tid][i] += Fy;
                                    fz_priv[tid][i] += Fz;
                                    fx_priv[tid][j] -= Fx;
                                    fy_priv[tid][j] -= Fy;
                                    fz_priv[tid][j] -= Fz;
                                    ++contacts;
                                }
                            }
                        }
                    }
                }
            }
        }

#pragma omp for schedule(static)
        for (int i = 0; i < N; ++i)
        {
            double sx = particles.fx[i];
            double sy = particles.fy[i];
            double sz = particles.fz[i];
            for (int t = 0; t < nthreads; ++t)
            {
                sx += fx_priv[t][i];
                sy += fy_priv[t][i];
                sz += fz_priv[t][i];
            }
            particles.fx[i] = sx;
            particles.fy[i] = sy;
            particles.fz[i] = sz;
        }
    }

    ContactStats stats;
    stats.contacts = contacts;
    stats.candidate_pairs = candidate_pairs;
    return stats;
#endif
}

long long compute_particle_contacts_parallel_private(ParticleSystem &particles,
                                                     const SimParams &params,
                                                     ContactSearchMethod method,
                                                     int chunk_size)
{
    return compute_particle_contacts_parallel_private_stats(particles, params, method, chunk_size).contacts;
}

long long compute_wall_contacts(ParticleSystem &particles, const SimParams &params)
{
    const int N = particles.N;
    long long contacts = 0;

#ifdef _OPENMP
#pragma omp parallel for reduction(+ : contacts) if (N > 200)
#endif
    for (int i = 0; i < N; ++i)
    {
        auto apply_wall = [&](double nx, double ny, double nz, double overlap)
        {
            if (overlap <= 0.0)
            {
                return;
            }
            const double vn = particles.vx[i] * nx + particles.vy[i] * ny + particles.vz[i] * nz;
            const double Fn = std::max(0.0, params.kn * overlap - params.gamma_n * vn);
            particles.fx[i] += Fn * nx;
            particles.fy[i] += Fn * ny;
            particles.fz[i] += Fn * nz;
            contacts += 1;
        };

        apply_wall(+1.0, 0.0, 0.0, particles.radius[i] - particles.x[i]);
        apply_wall(-1.0, 0.0, 0.0, particles.x[i] - (params.Lx - particles.radius[i]));
        apply_wall(0.0, +1.0, 0.0, particles.radius[i] - particles.y[i]);
        apply_wall(0.0, -1.0, 0.0, particles.y[i] - (params.Ly - particles.radius[i]));
        apply_wall(0.0, 0.0, +1.0, particles.radius[i] - particles.z[i]);
        apply_wall(0.0, 0.0, -1.0, particles.z[i] - (params.Lz - particles.radius[i]));
    }
    return contacts;
}

double compute_kinetic_energy(const ParticleSystem &particles)
{
    const int N = particles.N;
    double ke = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : ke) if (N > 200)
#endif
    for (int i = 0; i < N; ++i)
    {
        const double v2 = particles.vx[i] * particles.vx[i] +
                          particles.vy[i] * particles.vy[i] +
                          particles.vz[i] * particles.vz[i];
        ke += 0.5 * particles.mass[i] * v2;
    }
    return ke;
}

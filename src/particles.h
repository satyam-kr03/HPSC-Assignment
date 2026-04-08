#pragma once

#include <vector>

struct ParticleSystem
{
    int N = 0;

    std::vector<double> x, y, z;
    std::vector<double> vx, vy, vz;
    std::vector<double> fx, fy, fz;
    std::vector<double> mass;
    std::vector<double> radius;
};

struct SimParams
{
    double Lx = 1.0;
    double Ly = 1.0;
    double Lz = 1.0;

    double kn = 1e5;
    double gamma_n = 50.0;

    double gx = 0.0;
    double gy = 0.0;
    double gz = -9.81;

    double dt = 1e-5;
    double t_end = 0.02;
    int n_steps = 2000;

    int output_freq = 200;

    double uniform_mass = 1.0;
    double uniform_radius = 0.02;
};

void initialize_particles(ParticleSystem &particles, const SimParams &params, int N, unsigned seed = 42);

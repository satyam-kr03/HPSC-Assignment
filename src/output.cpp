#include "output.h"

#include <fstream>
#include <iomanip>
#include <stdexcept>

void initialize_timeseries_csv(const std::string &path)
{
    std::ofstream out(path, std::ios::trunc);
    if (!out)
    {
        throw std::runtime_error("Failed to create timeseries file: " + path);
    }
    out << "step,time,kinetic_energy,contacts\n";
}

void append_timeseries_csv(const std::string &path,
                           int step,
                           double time,
                           double kinetic_energy,
                           long long contacts)
{
    std::ofstream out(path, std::ios::app);
    if (!out)
    {
        throw std::runtime_error("Failed to append timeseries file: " + path);
    }
    out << step << ','
        << std::setprecision(16) << time << ','
        << std::setprecision(16) << kinetic_energy << ','
        << contacts << '\n';
}

void initialize_contact_profile_csv(const std::string &path)
{
    std::ofstream out(path, std::ios::trunc);
    if (!out)
    {
        throw std::runtime_error("Failed to create contact profile file: " + path);
    }
    out << "method,N,threads,chunk,dt,t_end,n_steps,use_parallel,total_runtime_s,contact_runtime_s,candidate_pairs,particle_contacts,wall_contacts,correctness_checks,max_force_diff\n";
}

void append_contact_profile_csv(const std::string &path,
                                const std::string &method,
                                int N,
                                int threads,
                                int chunk,
                                double dt,
                                double t_end,
                                int n_steps,
                                bool use_parallel,
                                double total_runtime_s,
                                double contact_runtime_s,
                                long long candidate_pairs,
                                long long particle_contacts,
                                long long wall_contacts,
                                int correctness_checks,
                                double max_force_diff)
{
    std::ofstream out(path, std::ios::app);
    if (!out)
    {
        throw std::runtime_error("Failed to append contact profile file: " + path);
    }

    out << method << ','
        << N << ','
        << threads << ','
        << chunk << ','
        << std::setprecision(16) << dt << ','
        << std::setprecision(16) << t_end << ','
        << n_steps << ','
        << (use_parallel ? 1 : 0) << ','
        << std::setprecision(16) << total_runtime_s << ','
        << std::setprecision(16) << contact_runtime_s << ','
        << candidate_pairs << ','
        << particle_contacts << ','
        << wall_contacts << ','
        << correctness_checks << ','
        << std::setprecision(16) << max_force_diff << '\n';
}

void write_snapshot_csv(const ParticleSystem &particles, const std::string &path, int step, double time)
{
    std::ofstream out(path, std::ios::trunc);
    if (!out)
    {
        throw std::runtime_error("Failed to create snapshot file: " + path);
    }

    out << "step,time,id,x,y,z,vx,vy,vz,fx,fy,fz,mass,radius\n";
    for (int i = 0; i < particles.N; ++i)
    {
        out << step << ','
            << std::setprecision(16) << time << ','
            << i << ','
            << particles.x[i] << ',' << particles.y[i] << ',' << particles.z[i] << ','
            << particles.vx[i] << ',' << particles.vy[i] << ',' << particles.vz[i] << ','
            << particles.fx[i] << ',' << particles.fy[i] << ',' << particles.fz[i] << ','
            << particles.mass[i] << ',' << particles.radius[i] << '\n';
    }
}

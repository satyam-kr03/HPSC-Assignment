#include "forces.h"
#include "integrator.h"
#include "output.h"
#include "particles.h"

#include <chrono>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

static ContactSearchMethod parse_contact_search_method(const std::string &method)
{
    if (method == "bruteforce")
    {
        return ContactSearchMethod::BruteForce;
    }
    if (method == "grid")
    {
        return ContactSearchMethod::Grid;
    }
    throw std::runtime_error("Unknown contact search method: " + method + " (use bruteforce|grid)");
}

static std::string contact_search_method_to_string(ContactSearchMethod method)
{
    return (method == ContactSearchMethod::Grid) ? "grid" : "bruteforce";
}

static void parse_args(int argc,
                       char **argv,
                       int &N,
                       SimParams &params,
                       bool &use_parallel,
                       int &threads,
                       int &chunk_size,
                       std::string &outdir,
                       ContactSearchMethod &contact_method)
{
    for (int i = 1; i < argc; ++i)
    {
        const std::string a = argv[i];
        auto next = [&](const std::string &key) -> std::string
        {
            if (i + 1 >= argc)
            {
                throw std::runtime_error("Missing value for argument: " + key);
            }
            return argv[++i];
        };

        if (a == "--N")
            N = std::stoi(next(a));
        else if (a == "--dt")
            params.dt = std::stod(next(a));
        else if (a == "--t_end")
            params.t_end = std::stod(next(a));
        else if (a == "--output_freq")
            params.output_freq = std::stoi(next(a));
        else if (a == "--kn")
            params.kn = std::stod(next(a));
        else if (a == "--gamma")
            params.gamma_n = std::stod(next(a));
        else if (a == "--radius")
            params.uniform_radius = std::stod(next(a));
        else if (a == "--mass")
            params.uniform_mass = std::stod(next(a));
        else if (a == "--parallel")
            use_parallel = true;
        else if (a == "--threads")
            threads = std::stoi(next(a));
        else if (a == "--chunk")
            chunk_size = std::stoi(next(a));
        else if (a == "--outdir")
            outdir = next(a);
        else if (a == "--contact_search")
            contact_method = parse_contact_search_method(next(a));
        else if (a == "--help")
        {
            std::cout
                << "Usage: ./dem_[serial|parallel] [options]\n"
                << "  --N <int>            Number of particles (default 200)\n"
                << "  --dt <double>        Time step (default 1e-5)\n"
                << "  --t_end <double>     End time (default 0.02)\n"
                << "  --output_freq <int>  Output frequency in steps (default 200)\n"
                << "  --kn <double>        Normal stiffness\n"
                << "  --gamma <double>     Damping\n"
                << "  --radius <double>    Uniform particle radius\n"
                << "  --mass <double>      Uniform particle mass\n"
                << "  --parallel           Use OpenMP contact kernel\n"
                << "  --threads <int>      OpenMP threads\n"
                << "  --chunk <int>        Dynamic schedule chunk size\n"
                << "  --contact_search <method> Contact search: bruteforce|grid (default bruteforce)\n"
                << "  --outdir <path>      Output directory (default results)\n";
            std::exit(0);
        }
        else
        {
            throw std::runtime_error("Unknown argument: " + a);
        }
    }

    if (params.dt <= 0.0 || params.t_end <= 0.0 || params.output_freq <= 0)
    {
        throw std::runtime_error("Invalid time integration parameters");
    }
    params.n_steps = static_cast<int>(params.t_end / params.dt);
    if (params.n_steps <= 0)
    {
        throw std::runtime_error("Computed n_steps <= 0");
    }
}

int main(int argc, char **argv)
{
    try
    {
        int N = 200;
        SimParams params;
        bool use_parallel = false;
        int threads = 1;
        int chunk_size = 16;
        std::string outdir = "results";
        ContactSearchMethod contact_method = ContactSearchMethod::BruteForce;

        parse_args(argc, argv, N, params, use_parallel, threads, chunk_size, outdir, contact_method);

#ifdef _OPENMP
        if (threads > 0)
            omp_set_num_threads(threads);
#else
        (void)threads;
#endif

        std::filesystem::create_directories(outdir);

        ParticleSystem particles;
        initialize_particles(particles, params, N, 42);

        const std::string timeseries_path = outdir + "/timeseries.csv";
        const std::string contact_profile_path = outdir + "/contact_profile.csv";
        initialize_timeseries_csv(timeseries_path);
        initialize_contact_profile_csv(contact_profile_path);

        auto wall_total_start = std::chrono::steady_clock::now();

        double t = 0.0;
        double t_contacts = 0.0;
        long long total_particle_contacts = 0;
        long long total_wall_contacts = 0;
        long long total_candidate_pairs = 0;
        constexpr int checks_performed = 0;
        constexpr double max_force_diff_observed = 0.0;

        auto run_contacts = [&](ContactSearchMethod method) -> ContactStats
        {
            return use_parallel
                       ? compute_particle_contacts_parallel_private_stats(particles, params, method, chunk_size)
                       : compute_particle_contacts_serial_stats(particles, params, method);
        };

        for (int step = 0; step < params.n_steps; ++step)
        {
            zero_forces(particles);
            add_gravity(particles, params);

            auto tic = std::chrono::steady_clock::now();
            ContactStats contact_stats = run_contacts(contact_method);
            auto toc = std::chrono::steady_clock::now();
            t_contacts += std::chrono::duration<double>(toc - tic).count();

            total_particle_contacts += contact_stats.contacts;
            total_candidate_pairs += contact_stats.candidate_pairs;

            long long wall_contacts = compute_wall_contacts(particles, params);
            total_wall_contacts += wall_contacts;

            integrate_particles(particles, params);

            if (step % params.output_freq == 0 || step == params.n_steps - 1)
            {
                const double ke = compute_kinetic_energy(particles);
                append_timeseries_csv(timeseries_path, step, t, ke, contact_stats.contacts + wall_contacts);

                const std::string snap = outdir + "/snapshot_step_" + std::to_string(step) + ".csv";
                write_snapshot_csv(particles, snap, step, t);

                std::cout << "step=" << std::setw(6) << step
                          << " t=" << std::fixed << std::setprecision(6) << t
                          << " KE=" << std::scientific << std::setprecision(6) << ke
                          << " contacts=" << (contact_stats.contacts + wall_contacts)
                          << '\n';
            }

            t += params.dt;
        }

        const double t_total = std::chrono::duration<double>(
                                   std::chrono::steady_clock::now() - wall_total_start)
                                   .count();

        std::cout << "\nProfiling summary\n";
        std::cout << "-----------------\n";
        std::cout << "compute_particle_contacts: " << t_contacts << " s\n";
        std::cout << "TOTAL                    : " << t_total << " s\n";
        std::cout << "CONTACT_METRICS          : method=" << contact_search_method_to_string(contact_method)
                  << " candidates=" << total_candidate_pairs
                  << " particle_contacts=" << total_particle_contacts
                  << " wall_contacts=" << total_wall_contacts
                  << " checks=" << checks_performed
                  << " max_force_diff=" << max_force_diff_observed
                  << '\n';

        append_contact_profile_csv(contact_profile_path,
                                   contact_search_method_to_string(contact_method),
                                   N,
                                   threads,
                                   chunk_size,
                                   params.dt,
                                   params.t_end,
                                   params.n_steps,
                                   use_parallel,
                                   t_total,
                                   t_contacts,
                                   total_candidate_pairs,
                                   total_particle_contacts,
                                   total_wall_contacts,
                                   checks_performed,
                                   max_force_diff_observed);

        return 0;
    }
    catch (const std::exception &ex)
    {
        std::cerr << "Error: " << ex.what() << '\n';
        return 1;
    }
}

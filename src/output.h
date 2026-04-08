#pragma once

#include "particles.h"

#include <string>

void initialize_timeseries_csv(const std::string &path);
void append_timeseries_csv(const std::string &path, int step, double time, double kinetic_energy, long long contacts);
void initialize_contact_profile_csv(const std::string &path);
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
                                double max_force_diff);
void write_snapshot_csv(const ParticleSystem &particles, const std::string &path, int step, double time);

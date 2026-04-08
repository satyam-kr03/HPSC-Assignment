#pragma once

#include "particles.h"

enum class ContactSearchMethod
{
    BruteForce,
    Grid
};

struct ContactStats
{
    long long contacts = 0;
    long long candidate_pairs = 0;
};

void zero_forces(ParticleSystem &particles);
void add_gravity(ParticleSystem &particles, const SimParams &params);

ContactStats compute_particle_contacts_serial_stats(ParticleSystem &particles,
                                                    const SimParams &params,
                                                    ContactSearchMethod method = ContactSearchMethod::BruteForce);
ContactStats compute_particle_contacts_parallel_private_stats(ParticleSystem &particles,
                                                              const SimParams &params,
                                                              ContactSearchMethod method = ContactSearchMethod::BruteForce,
                                                              int chunk_size = 16);

long long compute_particle_contacts_serial(ParticleSystem &particles,
                                           const SimParams &params,
                                           ContactSearchMethod method = ContactSearchMethod::BruteForce);
long long compute_particle_contacts_parallel_private(ParticleSystem &particles,
                                                     const SimParams &params,
                                                     ContactSearchMethod method = ContactSearchMethod::BruteForce,
                                                     int chunk_size = 16);

long long compute_wall_contacts(ParticleSystem &particles, const SimParams &params);
double compute_kinetic_energy(const ParticleSystem &particles);

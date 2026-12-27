// Group-orbit quotient TabuCol solver for upper bounds on chi(J(n, w)).
// Compile:
//   clang++ -O3 -std=c++20 -Wall -Wextra -Werror -march=native -pthread \
//       src/johnson_orbit_tabu.cpp -o johnson_orbit_tabu
// Usage:
//   ./johnson_orbit_tabu <n> <w> <K> <group> <seconds> <threads> <seed>
// Examples:
//   ./johnson_orbit_tabu 14 7 13 c7 60 16 1
//   ./johnson_orbit_tabu 16 8 14 e4 60 16 1

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <limits>
#include <random>
#include <string>
#include <thread>
#include <vector>

using Perm = std::vector<int>;

static bool parse_int(const char* s, int& out) {
    if (!s || *s == '\0' || std::isspace(static_cast<unsigned char>(*s))) return false;
    errno = 0;
    char* end = nullptr;
    long v = std::strtol(s, &end, 10);
    if (errno != 0 || end == s || *end != '\0') return false;
    if (v < std::numeric_limits<int>::min() || v > std::numeric_limits<int>::max()) return false;
    out = static_cast<int>(v);
    return true;
}

static bool parse_u64(const char* s, uint64_t& out) {
    if (!s || !std::isdigit(static_cast<unsigned char>(*s))) return false;
    errno = 0;
    char* end = nullptr;
    unsigned long long v = std::strtoull(s, &end, 10);
    if (errno != 0 || end == s || *end != '\0') return false;
    out = static_cast<uint64_t>(v);
    return true;
}

static bool parse_pos_double(const char* s, double& out) {
    if (!s || *s == '\0' || std::isspace(static_cast<unsigned char>(*s))) return false;
    errno = 0;
    char* end = nullptr;
    double v = std::strtod(s, &end);
    if (errno != 0 || end == s || *end != '\0' || !std::isfinite(v) || v <= 0.0) return false;
    out = v;
    return true;
}

static int run_solver(int argc, char** argv) {
    const char* prog = (argc > 0 && argv && argv[0]) ? argv[0] : "johnson_orbit_tabu";
    if (argc < 8) {
        std::fprintf(stderr, "Usage: %s n w K group(cM|eR) seconds threads seed\n", prog);
        return 2;
    }
    int n = 0, w = 0, K = 0, num_threads = 0;
    double max_secs = 0.0;
    uint64_t seed = 0;
    const std::string group_spec = argv[4];
    if (!parse_int(argv[1], n) || !parse_int(argv[2], w) || !parse_int(argv[3], K) ||
        !parse_pos_double(argv[5], max_secs) || !parse_int(argv[6], num_threads) || !parse_u64(argv[7], seed)) {
        std::fprintf(stderr, "Invalid numeric argument.\n");
        return 2;
    }

    if (n <= 0 || n > 20 || w <= 0 || w >= n || K <= 0 || K > n || num_threads <= 0 || num_threads > 256) {
        std::fprintf(stderr, "Invalid parameters (require 0 < w < n <= 20, 0 < K <= n, 1 <= threads <= 256, seconds > 0).\n");
        return 2;
    }

    std::vector<Perm> gens;
    if (group_spec.size() >= 2 && group_spec[0] == 'c') {
        int m = 0;
        if (!parse_int(group_spec.c_str() + 1, m) || m < 1 || m > n) {
            std::fprintf(stderr, "Invalid cyclic block size in %s for n=%d.\n", group_spec.c_str(), n);
            return 2;
        }
        if (m > 1) {
            Perm p(static_cast<size_t>(n));
            for (int i = 0; i < n; ++i) {
                int block = i / m;
                p[static_cast<size_t>(i)] = ((block + 1) * m <= n) ? (block * m + ((i % m) + 1) % m) : i;
            }
            gens.push_back(std::move(p));
        }
    } else if (group_spec.size() >= 2 && group_spec[0] == 'e') {
        int r = 0;
        if (!parse_int(group_spec.c_str() + 1, r) || r < 1 || r > 20 || (1 << r) > n || (n % (1 << r)) != 0) {
            std::fprintf(stderr, "Invalid elementary abelian spec %s: 2^r must divide n=%d.\n",
                         group_spec.c_str(), n);
            return 2;
        }
        for (int j = 0; j < r; ++j) {
            Perm p(static_cast<size_t>(n));
            for (int i = 0; i < n; ++i) {
                int target = i ^ (1 << j);
                if (target < 0 || target >= n) {
                    std::fprintf(stderr, "Generator image %d out of range [0, %d).\n", target, n);
                    return 2;
                }
                p[static_cast<size_t>(i)] = target;
            }
            gens.push_back(std::move(p));
        }
    } else {
        std::fprintf(stderr, "Unknown group spec: %s\n", group_spec.c_str());
        return 2;
    }

    // Enumerate all w-subsets and partition into group orbits.
    const int total_masks = 1 << n;
    std::vector<int> orb_id(static_cast<size_t>(total_masks), -1);
    std::vector<std::vector<int>> orbits;

    for (int m = 0; m < total_masks; ++m) {
        if (__builtin_popcount(static_cast<unsigned int>(m)) != w || orb_id[static_cast<size_t>(m)] >= 0) continue;
        int oid = static_cast<int>(orbits.size());
        orbits.push_back({m});
        orb_id[static_cast<size_t>(m)] = oid;
        for (size_t q = 0; q < orbits[static_cast<size_t>(oid)].size(); ++q) {
            int x = orbits[static_cast<size_t>(oid)][q];
            for (const auto& p : gens) {
                int y = 0;
                for (int i = 0; i < n; ++i) {
                    if ((x >> i) & 1) y |= (1 << p[static_cast<size_t>(i)]);
                }
                if (orb_id[static_cast<size_t>(y)] < 0) {
                    orb_id[static_cast<size_t>(y)] = oid;
                    orbits[static_cast<size_t>(oid)].push_back(y);
                }
            }
        }
    }

    // Build quotient adjacency list; abort if any orbit contains an internal edge.
    const size_t V = orbits.size();
    const size_t Ku = static_cast<size_t>(K);
    if (V == 0 || V > std::numeric_limits<size_t>::max() / Ku) {
        std::fprintf(stderr, "Quotient size overflow or empty.\n");
        return 2;
    }
    std::vector<std::vector<int>> adj(V);
    for (size_t o = 0; o < V; ++o) {
        int rep = orbits[o][0];
        for (int i = 0; i < n; ++i) {
            if (!((rep >> i) & 1)) continue;
            for (int j = 0; j < n; ++j) {
                if ((rep >> j) & 1) continue;
                int u = orb_id[static_cast<size_t>(rep ^ (1 << i) ^ (1 << j))];
                if (u == static_cast<int>(o)) {
                    std::printf("J(%d,%d) %s: self-adjacent orbit (invalid group)\n", n, w, group_spec.c_str());
                    return 1;
                }
                adj[o].push_back(u);
            }
        }
        std::sort(adj[o].begin(), adj[o].end());
        adj[o].erase(std::unique(adj[o].begin(), adj[o].end()), adj[o].end());
    }

    std::atomic<bool> done{false};
    std::atomic<bool> verified_written{false};
    std::atomic<bool> worker_error{false};
    std::atomic<int> best_conf{std::numeric_limits<int>::max()};
    std::atomic<long long> total_iters{0};
    auto t0 = std::chrono::steady_clock::now();

    struct ThreadJoinGuard {
        std::atomic<bool>& stop;
        std::vector<std::thread>& threads;
        ~ThreadJoinGuard() {
            stop.store(true, std::memory_order_relaxed);
            for (auto& th : threads) {
                if (th.joinable()) th.join();
            }
        }
    };

    std::vector<std::thread> pool;
    pool.reserve(static_cast<size_t>(num_threads));
    ThreadJoinGuard join_guard{done, pool};

    for (int t = 0; t < num_threads; ++t) {
        pool.emplace_back([&, t]() noexcept {
            try {
                const uint64_t tid_u64 = static_cast<uint64_t>(t);
                std::seed_seq sseq{
                    static_cast<uint32_t>(seed & 0xffffffffULL),
                    static_cast<uint32_t>((seed >> 32) & 0xffffffffULL),
                    static_cast<uint32_t>(tid_u64),
                    0x9e3779b9U
                };
                std::mt19937 rng(sseq);

            while (!done.load(std::memory_order_relaxed)) {
                std::vector<int> col(V);
                std::vector<int> conflict_deg(V * Ku, 0);
                std::vector<long long> tabu_until(V * Ku, 0);

                for (size_t i = 0; i < V; ++i) {
                    int s = 0;
                    if (t % 2 == 0) {
                        for (int b = 0; b < n; ++b) {
                            if ((orbits[i][0] >> b) & 1) s += b;
                        }
                        s %= n;
                    } else {
                        s = static_cast<int>(rng() % static_cast<uint32_t>(K));
                    }
                    col[i] = (s < K) ? s : static_cast<int>(rng() % static_cast<uint32_t>(K));
                }

                int f = 0;
                for (size_t i = 0; i < V; ++i) {
                    for (int u : adj[i]) {
                        const size_t uu = static_cast<size_t>(u);
                        conflict_deg[i * Ku + static_cast<size_t>(col[uu])]++;
                        if (uu > i && col[uu] == col[i]) ++f;
                    }
                }

                std::vector<size_t> conflicted;
                std::vector<int> pos(V, -1);
                auto update_conf = [&](size_t i) {
                    bool is_conf = (conflict_deg[i * Ku + static_cast<size_t>(col[i])] > 0);
                    if (is_conf && pos[i] < 0) {
                        pos[i] = static_cast<int>(conflicted.size());
                        conflicted.push_back(i);
                    } else if (!is_conf && pos[i] >= 0) {
                        size_t z = conflicted.back();
                        conflicted[static_cast<size_t>(pos[i])] = z;
                        pos[z] = pos[i];
                        conflicted.pop_back();
                        pos[i] = -1;
                    }
                };
                for (size_t i = 0; i < V; ++i) update_conf(i);

                int local_best = f;
                long long last_improve = 0;
                for (long long it = 1;; ++it) {
                    if (f < best_conf.load(std::memory_order_relaxed)) {
                        int b = best_conf.load(std::memory_order_relaxed);
                        while (f < b && !best_conf.compare_exchange_weak(b, f)) {}
                    }
                    if (f == 0) {
                        if (!done.exchange(true)) {
                            bool ok = true;
                            for (int m = 0; m < total_masks && ok; ++m) {
                                int oid = orb_id[static_cast<size_t>(m)];
                                if (oid < 0) continue;
                                for (int i = 0; i < n && ok; ++i) {
                                    if (!((m >> i) & 1)) continue;
                                    for (int j = 0; j < n; ++j) {
                                        if ((m >> j) & 1) continue;
                                        int nid = orb_id[static_cast<size_t>(m ^ (1 << i) ^ (1 << j))];
                                        if (nid < 0 || col[static_cast<size_t>(oid)] == col[static_cast<size_t>(nid)]) {
                                            ok = false;
                                        }
                                    }
                                }
                            }
                            if (!ok) {
                                std::fprintf(stderr, "ERROR: full-graph verification failed for J(%d,%d) K=%d\n", n, w, K);
                                return;
                            }
                            std::string fn = "J_" + std::to_string(n) + "_" + std::to_string(w) + "_" + std::to_string(K) + ".txt";
                            std::ofstream out(fn);
                            for (int m = 0; m < total_masks; ++m) {
                                int oid = orb_id[static_cast<size_t>(m)];
                                if (oid >= 0) out << m << " " << col[static_cast<size_t>(oid)] << "\n";
                            }
                            out.flush();
                            out.close();
                            if (!out.good()) {
                                std::fprintf(stderr, "ERROR: failed writing witness file %s\n", fn.c_str());
                                return;
                            }
                            verified_written.store(true, std::memory_order_release);
                            std::printf("*** FOUND J(%d,%d) K=%d %s orbits=%zu fullcheck=1\n",
                                        n, w, K, group_spec.c_str(), V);
                        }
                        return;
                    }
                    if ((it & 1023) == 0) {
                        total_iters.fetch_add(1024, std::memory_order_relaxed);
                        if (done.load(std::memory_order_relaxed) ||
                            std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() > max_secs) {
                            done.store(true, std::memory_order_relaxed);
                            return;
                        }
                    }
                    if (it - last_improve > 3000000) break;

                    int best_delta = std::numeric_limits<int>::max();
                    size_t best_i = V;
                    int best_c = -1;
                    uint32_t tie_cnt = 0;
                    for (size_t i : conflicted) {
                        int ci = conflict_deg[i * Ku + static_cast<size_t>(col[i])];
                        for (int k = 0; k < K; ++k) {
                            if (k == col[i]) continue;
                            int delta = conflict_deg[i * Ku + static_cast<size_t>(k)] - ci;
                            if (tabu_until[i * Ku + static_cast<size_t>(k)] > it && f + delta >= local_best) continue;
                            if (delta < best_delta) {
                                best_delta = delta;
                                best_i = i;
                                best_c = k;
                                tie_cnt = 1;
                            } else if (delta == best_delta && (rng() % (++tie_cnt)) == 0) {
                                best_i = i;
                                best_c = k;
                            }
                        }
                    }
                    if (best_i >= V) continue;

                    int old_c = col[best_i];
                    col[best_i] = best_c;
                    f += best_delta;
                    tabu_until[best_i * Ku + static_cast<size_t>(old_c)] =
                        it + static_cast<long long>(0.6 * static_cast<double>(conflicted.size())) + static_cast<long long>(rng() % 10);
                    for (int u : adj[best_i]) {
                        const size_t uu = static_cast<size_t>(u);
                        conflict_deg[uu * Ku + static_cast<size_t>(old_c)]--;
                        conflict_deg[uu * Ku + static_cast<size_t>(best_c)]++;
                        update_conf(uu);
                    }
                    update_conf(best_i);
                    if (f < local_best) {
                        local_best = f;
                        last_improve = it;
                    }
                }
            }
            } catch (const std::exception& ex) {
                worker_error.store(true, std::memory_order_relaxed);
                done.store(true, std::memory_order_relaxed);
                std::fprintf(stderr, "Worker %d error: %s\n", t, ex.what());
            } catch (...) {
                worker_error.store(true, std::memory_order_relaxed);
                done.store(true, std::memory_order_relaxed);
                std::fprintf(stderr, "Worker %d unknown error.\n", t);
            }
        });
    }

    for (auto& th : pool) {
        if (th.joinable()) th.join();
    }
    if (worker_error.load(std::memory_order_relaxed)) {
        return 2;
    }
    std::printf("J(%d,%d) K=%d %s orbits=%zu best_conf=%d verified=%d iters=%lld\n",
                n, w, K, group_spec.c_str(), V, best_conf.load(), verified_written.load() ? 1 : 0, total_iters.load());
    return verified_written.load() ? 0 : 1;
}

int main(int argc, char** argv) {
    try {
        return run_solver(argc, argv);
    } catch (const std::exception& ex) {
        std::fprintf(stderr, "Fatal error: %s\n", ex.what());
        return 2;
    }
}

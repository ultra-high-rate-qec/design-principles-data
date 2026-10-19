// One-shot and persistent transport wrapper for the active exact CPM verifier.
//
// The exact SearchEngine implementation is maintained in the adjacent active
// core header. This wrapper gives both one-shot and persistent invocations
// deterministic ordered root parallelism. --batch-stdio adds a synchronous
// TSV request loop that caches only the most recently parsed and lifted CPM
// instance.

#include "sparse_cpm_distance_core.hpp"
#include "normalizer_even_weight.hpp"

#include <memory>

namespace {

struct PreparedInstance {
    Instance instance;
    int n = 0;
    std::vector<std::vector<int>> hx;
    std::vector<std::vector<int>> hz;
    std::optional<normalizer_even_weight::AllOnesRowCombination>
        hx_even_weight_certificate;
    std::optional<normalizer_even_weight::AllOnesRowCombination>
        hz_even_weight_certificate;
};

PreparedInstance prepare_instance(const std::string& path) {
    PreparedInstance prepared;
    prepared.instance = read_instance(path);
    prepared.n = prepared.instance.p * prepared.instance.l;
    prepared.hx = lifted_rows(
        prepared.instance.ex,
        prepared.instance.p,
        prepared.instance.l
    );
    prepared.hz = lifted_rows(
        prepared.instance.ez,
        prepared.instance.p,
        prepared.instance.l
    );
    prepared.hx_even_weight_certificate =
        normalizer_even_weight::find_all_ones_row_combination(
            prepared.hx,
            prepared.n
        );
    prepared.hz_even_weight_certificate =
        normalizer_even_weight::find_all_ones_row_combination(
            prepared.hz,
            prepared.n
        );
    return prepared;
}

std::string solve_prepared(
    const PreparedInstance& prepared,
    const Options& options
) {
    const Instance& instance = prepared.instance;
    const int n = prepared.n;
    static const std::vector<std::vector<int>> empty;
    const std::vector<std::vector<int>>* checks = &prepared.hx;
    const std::vector<std::vector<int>>* stabilizers = &empty;
    const std::optional<normalizer_even_weight::AllOnesRowCombination>*
        even_weight_certificate = &prepared.hx_even_weight_certificate;
    if (options.mode == "css") {
        if (options.side == "X") {
            checks = &prepared.hz;
            stabilizers = &prepared.hx;
            even_weight_certificate = &prepared.hz_even_weight_certificate;
        } else {
            checks = &prepared.hx;
            stabilizers = &prepared.hz;
            even_weight_certificate = &prepared.hx_even_weight_certificate;
        }
    } else {
        checks = options.side == "X" ? &prepared.hx : &prepared.hz;
        even_weight_certificate = options.side == "X"
            ? &prepared.hx_even_weight_certificate
            : &prepared.hz_even_weight_certificate;
    }

    const bool kernel_even_weight = even_weight_certificate->has_value();
    int effective_max_weight = options.max_weight;
    if (kernel_even_weight && (effective_max_weight & 1)) {
        --effective_max_weight;
    }

    int root_count = n;
    if (options.qc_reduce) {
        if (!qc_root_reduction_supported(
                instance.p,
                effective_max_weight,
                kernel_even_weight
            )) {
            throw std::runtime_error(
                "QC anchor reduction requires a positive CPM lift size P"
            );
        }
        root_count = instance.l;
    }
    const int begin = std::max(0, options.root_start);
    const int end = options.root_end < 0
        ? root_count
        : std::min(root_count, options.root_end);
    if (begin >= end) {
        throw std::runtime_error("empty root range");
    }

    std::atomic<int> next_root(begin);
    std::atomic<int> best_witness_root(end);
    std::mutex result_mutex;
    std::vector<Result> results;
    const auto started = std::chrono::steady_clock::now();

    const int worker_count = std::min(
        std::max(1, options.threads),
        end - begin
    );
    std::vector<std::atomic<bool>> worker_stops(
        static_cast<std::size_t>(worker_count)
    );
    std::vector<std::atomic<int>> active_roots(
        static_cast<std::size_t>(worker_count)
    );
    for (int worker = 0; worker < worker_count; ++worker) {
        worker_stops[worker].store(false);
        active_roots[worker].store(-1);
    }

    std::vector<std::thread> workers;
    for (int worker = 0; worker < worker_count; ++worker) {
        workers.emplace_back([&, worker] {
            SearchEngine engine(
                n,
                *checks,
                *stabilizers,
                effective_max_weight,
                worker_stops[worker]
            );
            while (true) {
                const int root = next_root.fetch_add(1);
                if (root >= end) {
                    break;
                }

                // Publish the active root before resetting the local stop flag.
                // The second best-root check closes the race with a worker that
                // lowers the cutoff between these two stores.
                active_roots[worker].store(root);
                worker_stops[worker].store(false);
                if (
                    options.stop_on_witness &&
                    root > best_witness_root.load()
                ) {
                    active_roots[worker].store(-1);
                    break;
                }

                const Result result = engine.run_root(root);
                {
                    std::lock_guard<std::mutex> lock(result_mutex);
                    results.push_back(result);
                    if (!options.quiet) {
                        std::cerr
                            << "root " << root
                            << " states=" << result.stats.states
                            << " found=" << result.found
                            << " sec=" << result.elapsed_sec << '\n';
                    }
                }

                if (result.found && options.stop_on_witness) {
                    int cutoff = best_witness_root.load();
                    while (
                        root < cutoff &&
                        !best_witness_root.compare_exchange_weak(cutoff, root)
                    ) {
                    }
                    cutoff = best_witness_root.load();
                    for (
                        int other = 0;
                        other < worker_count;
                        ++other
                    ) {
                        if (active_roots[other].load() > cutoff) {
                            worker_stops[other].store(true);
                        }
                    }
                }
                active_roots[worker].store(-1);
            }
            active_roots[worker].store(-1);
        });
    }
    for (auto& worker : workers) {
        worker.join();
    }

    std::sort(
        results.begin(),
        results.end(),
        [](const Result& left, const Result& right) {
            return left.root < right.root;
        }
    );

    Stats total;
    Stats speculative_total;
    bool found = false;
    Result witness;
    std::vector<int> completed_roots;
    std::vector<int> speculative_roots;
    const int committed_end = options.stop_on_witness
        ? best_witness_root.load()
        : end;
    for (const Result& result : results) {
        if (result.root > committed_end) {
            speculative_total += result.stats;
            speculative_roots.push_back(result.root);
            continue;
        }
        total += result.stats;
        completed_roots.push_back(result.root);
        if (result.found && !found) {
            found = true;
            witness = result;
        }
    }
    const bool complete = !found &&
        static_cast<int>(results.size()) == end - begin;
    const double elapsed_sec = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - started
    ).count();

    std::ostringstream json;
    json << "{\n"
         << "  \"schema\":\"spectral-pair-partition-distance-v0.1\",\n"
         << "  \"instance\":\"" << instance.name << "\",\n"
         << "  \"mode\":\"" << options.mode << "\",\n"
         << "  \"side\":\"" << options.side << "\",\n"
         << "  \"n\":" << n << ",\n"
         << "  \"P\":" << instance.p << ",\n"
         << "  \"base_columns\":" << instance.l << ",\n"
         << "  \"max_weight\":" << options.max_weight << ",\n"
         << "  \"effective_max_weight\":" << effective_max_weight << ",\n"
         << "  \"kernel_even_weight\":"
         << (kernel_even_weight ? "true" : "false") << ",\n"
         << "  \"kernel_even_weight_certificate\":";
    if (kernel_even_weight) {
        json << "{\"schema\":\"all_ones_row_combination_v1\","
             << "\"type\":\"all_ones_row_combination_v1\","
             << "\"row_indices\":";
        print_array(json, even_weight_certificate->value().row_indices);
        json << '}';
    } else {
        json << "null";
    }
    json << ",\n"
         << "  \"qc_root_reduction\":"
         << (options.qc_reduce ? "true" : "false") << ",\n"
         << "  \"root_start\":" << begin << ",\n"
         << "  \"root_end\":" << end << ",\n"
         << "  \"requested_root_threads\":" << options.threads << ",\n"
         << "  \"root_threads\":" << worker_count << ",\n"
         << "  \"ordered_root_stop\":true,\n"
         << "  \"lower_bound_policy\":\""
         << (
             exact_packing_component_limit > 0
                 ? "greedy_plus_exact_component_packing"
                 : "greedy_set_packing"
         )
         << "\",\n"
         << "  \"exact_packing_component_limit\":"
         << exact_packing_component_limit << ",\n"
         << "  \"complete\":" << (complete ? "true" : "false") << ",\n"
         << "  \"found\":" << (found ? "true" : "false") << ",\n"
         << "  \"completed_roots\":";
    print_array(json, completed_roots);
    json << ",\n  \"speculative_roots\":";
    print_array(json, speculative_roots);
    json << ",\n  \"witness\":";
    if (found) {
        json << "{\"weight\":" << witness.witness_weight << ",\"support\":";
        print_array(json, support_list(witness.witness, n));
        json << '}';
    } else {
        json << "null";
    }
    json << ",\n  \"stats\":{"
         << "\"states\":" << total.states << ','
         << "\"branches\":" << total.branches << ','
         << "\"weight_prunes\":" << total.weight_prunes << ','
         << "\"lower_bound_prunes\":" << total.lower_prunes << ','
         << "\"infeasible_prunes\":" << total.infeasible_prunes << ','
         << "\"kernel_circuits\":" << total.kernel_circuits << ','
         << "\"stabilizer_circuits\":" << total.stabilizer_circuits << ','
         << "\"exact_packing_attempts\":"
         << total.exact_packing_attempts << ','
         << "\"exact_packing_prunes\":" << total.exact_packing_prunes
         << "},\n  \"speculative_stats\":{"
         << "\"states\":" << speculative_total.states << ','
         << "\"branches\":" << speculative_total.branches << ','
         << "\"weight_prunes\":" << speculative_total.weight_prunes << ','
         << "\"lower_bound_prunes\":" << speculative_total.lower_prunes << ','
         << "\"infeasible_prunes\":"
         << speculative_total.infeasible_prunes << ','
         << "\"kernel_circuits\":"
         << speculative_total.kernel_circuits << ','
         << "\"stabilizer_circuits\":"
         << speculative_total.stabilizer_circuits << ','
         << "\"exact_packing_attempts\":"
         << speculative_total.exact_packing_attempts << ','
         << "\"exact_packing_prunes\":"
         << speculative_total.exact_packing_prunes
         << "},\n  \"elapsed_sec\":" << elapsed_sec << "\n}\n";
    return json.str();
}

std::vector<std::string> split_tsv(const std::string& line) {
    std::vector<std::string> fields;
    std::size_t begin = 0;
    while (true) {
        const std::size_t end = line.find('\t', begin);
        if (end == std::string::npos) {
            fields.push_back(line.substr(begin));
            break;
        }
        fields.push_back(line.substr(begin, end - begin));
        begin = end + 1;
    }
    return fields;
}

std::string protocol_error(std::string message) {
    for (char& value : message) {
        if (value == '\t' || value == '\n' || value == '\r') {
            value = ' ';
        }
    }
    return message;
}

int run_batch_server() {
    std::unique_ptr<PreparedInstance> cached;
    std::string cached_path;
    std::string cached_key;
    std::cout << "READY\t2\n" << std::flush;

    std::string line;
    while (std::getline(std::cin, line)) {
        const std::vector<std::string> fields = split_tsv(line);
        if (fields.size() == 1 && fields[0] == "QUIT") {
            std::cout << "BYE\n" << std::flush;
            return 0;
        }

        const std::string request_id =
            fields.size() > 1 ? fields[1] : "-";
        try {
            if (fields.size() != 8 || fields[0] != "RUN") {
                throw std::runtime_error(
                    "expected RUN, id, input, output, side, weight, "
                    "threads, cache key"
                );
            }
            if (request_id.empty()) {
                throw std::runtime_error("request id is required");
            }
            if (fields[2].empty() || fields[3].empty()) {
                throw std::runtime_error("input and output paths are required");
            }
            if (fields[2] == fields[3]) {
                throw std::runtime_error("input and output paths must differ");
            }
            if (fields[4] != "X" && fields[4] != "Z") {
                throw std::runtime_error("side must be X or Z");
            }
            std::size_t consumed = 0;
            const int max_weight = std::stoi(fields[5], &consumed);
            if (consumed != fields[5].size()) {
                throw std::runtime_error("max weight must be an integer");
            }
            if (max_weight < 1) {
                throw std::runtime_error("max weight must be positive");
            }
            consumed = 0;
            const int threads = std::stoi(fields[6], &consumed);
            if (consumed != fields[6].size()) {
                throw std::runtime_error("threads must be an integer");
            }
            if (threads < 1 || threads > 256) {
                throw std::runtime_error("threads must be in [1,256]");
            }
            const bool valid_cache_key =
                fields[7].size() == 64 &&
                std::all_of(
                    fields[7].begin(),
                    fields[7].end(),
                    [](char value) {
                        return (value >= '0' && value <= '9') ||
                            (value >= 'a' && value <= 'f');
                    }
                );
            if (!valid_cache_key) {
                throw std::runtime_error(
                    "cache key must be a lowercase SHA-256 digest"
                );
            }

            const bool cache_hit = cached &&
                cached_path == fields[2] &&
                cached_key == fields[7];
            if (!cache_hit) {
                auto replacement = std::make_unique<PreparedInstance>(
                    prepare_instance(fields[2])
                );
                cached = std::move(replacement);
                cached_path = fields[2];
                cached_key = fields[7];
            }

            Options options;
            options.input = fields[2];
            options.output = fields[3];
            options.mode = "css";
            options.side = fields[4];
            options.max_weight = max_weight;
            options.threads = threads;
            options.quiet = true;
            const std::string json = solve_prepared(*cached, options);
            std::ofstream output(options.output);
            if (!output) {
                throw std::runtime_error(
                    "cannot open output: " + options.output
                );
            }
            output << json;
            output.close();
            if (!output) {
                throw std::runtime_error(
                    "cannot finish output: " + options.output
                );
            }
            std::cout
                << "OK\t" << request_id << '\t'
                << (cache_hit ? '1' : '0') << '\n'
                << std::flush;
        } catch (const std::exception& error) {
            std::cout
                << "ERROR\t" << request_id << '\t'
                << protocol_error(error.what()) << '\n'
                << std::flush;
        }
    }
    return 0;
}

int run_one_shot(int argc, char** argv) {
    try {
        const Options options = parse_options(argc, argv);
        const PreparedInstance prepared = prepare_instance(options.input);
        const std::string json = solve_prepared(prepared, options);
        if (!options.output.empty()) {
            std::ofstream output(options.output);
            if (!output) {
                throw std::runtime_error(
                    "cannot open output: " + options.output
                );
            }
            output << json;
            output.close();
            if (!output) {
                throw std::runtime_error(
                    "cannot finish output: " + options.output
                );
            }
        }
        std::cout << json;
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "cpm_distance: " << error.what() << '\n';
        return 2;
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--batch-stdio") {
        return run_batch_server();
    }
    return run_one_shot(argc, argv);
}

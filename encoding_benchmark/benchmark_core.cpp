#include <iostream>
#include <vector>
#include <string>
#include <chrono>
#include <numeric>
#include <cassert>
#include <cmath>
#include <iomanip>
#include <fstream>
#include <filesystem>
#include <algorithm>
#include <map>
#include <set>
#include <functional>
#include <thread>
#include <atomic>
#include <random>
#include <limits>
#include <exception>
#include <type_traits>
#include <windows.h>
#include <psapi.h>

#include "utils/csv_reader.h"
#include "algorithms/chimp.h"
#include "algorithms/elf.h"
#include "algorithms/gorilla.h"
#include "algorithms/rle.h"
#include "algorithms/huffman.h"
#include "algorithms/reger.h"
#include "algorithms/acluster.h"
#include "algorithms/kcluster.h"
#include "algorithms/kcluster_kmeans.h"
#include "algorithms/cluster_encoder_logic.h"
#include <sstream>
#include "utils/type_converter.h"
#include "algorithms/alp.h"
#include "algorithms/secondary_compressor.h"
#include "algorithms/vortex.h"
#include "utils/debug.h"

std::ofstream resultsFile;
std::ofstream memoryResultsFile;
std::map<std::string, std::vector<double>> methodMemoryBytes;
const int PAGE_POINTS = 10000;
std::string currentScenario = "original";

struct LoggedResultRecord {
    std::string scenario;
    std::string dataset;
    std::string algorithm;
    int dim;
    int rows;
    double compression_ratio;
    double enc_avg_ns;
    double dec_avg_ns;
};

std::vector<LoggedResultRecord> loggedResults;

void init_results_csv(const std::string& filepath) {
    resultsFile.open(filepath);
    if (!resultsFile.is_open()) {
        std::cerr << "Error: Could not open results file for writing: " << filepath << std::endl;
        exit(1);
    }

    resultsFile << "Scenario,Dataset,Algorithm,Dimensions,Rows,OriginalSize_Bytes,CompressedSize_Bytes,CompressionRatio,BytesPerPoint,"
                << "EncTime_Avg_ns,EncTime_Min_ns,EncTime_Max_ns,"
                << "DecTime_Avg_ns,DecTime_Min_ns,DecTime_Max_ns\n";
}

void init_memory_csv(const std::string& filepath) {
    memoryResultsFile.open(filepath);
    if (!memoryResultsFile.is_open()) {
        std::cerr << "Error: Could not open memory results file for writing: " << filepath << std::endl;
        exit(1);
    }
    memoryResultsFile << "Scenario,Dataset,Algorithm,PageRows,PeakEncodePrivateBytes\n";
}

void log_memory_to_csv(const std::string& dataset, const std::string& algo, int page_rows, double peak_bytes) {
    if (!memoryResultsFile.is_open()) return;
    memoryResultsFile << currentScenario << "," << dataset << "," << algo << "," << page_rows << "," << std::fixed << std::setprecision(0) << peak_bytes << "\n";
    memoryResultsFile.flush();
    methodMemoryBytes[currentScenario + "|" + algo].push_back(peak_bytes);
}

void write_memory_method_average_csv(const std::string& filepath) {
    std::ofstream out(filepath);
    if (!out.is_open()) return;
    out << "Algorithm,AvgPeakEncodePrivateBytes\n";
    for (const auto& kv : methodMemoryBytes) {
        if (kv.second.empty()) continue;
        double avg = std::accumulate(kv.second.begin(), kv.second.end(), 0.0) / kv.second.size();
        out << kv.first << "," << std::fixed << std::setprecision(0) << avg << "\n";
    }
}

void log_result_to_csv(
    const std::string& dataset, const std::string& algo, int dim, int rows,
    long long orig_size, double comp_size,
    double enc_avg, double enc_min, double enc_max,
    double dec_avg, double dec_min, double dec_max
) {
    if (!resultsFile.is_open()) return;

    double ratio = (comp_size > 0) ? (double)orig_size / comp_size : 0;
    double bpp = (rows * dim > 0) ? comp_size / (double)(rows * dim) : 0;

    resultsFile << currentScenario << "," << dataset << "," << algo << "," << dim << "," << rows << ","
                << orig_size << "," << std::fixed << std::setprecision(0) << comp_size << ","
                << std::setprecision(4) << ratio << "," << bpp << ","
                << std::setprecision(2) << enc_avg << "," << enc_min << "," << enc_max << ","
                << dec_avg << "," << dec_min << "," << dec_max << "\n";
    resultsFile.flush();

    loggedResults.push_back({currentScenario, dataset, algo, dim, rows, ratio, enc_avg, dec_avg});
}

uint64_t get_process_private_bytes() {
    PROCESS_MEMORY_COUNTERS_EX pmc;
    if (GetProcessMemoryInfo(GetCurrentProcess(), reinterpret_cast<PROCESS_MEMORY_COUNTERS*>(&pmc), sizeof(pmc))) {
        return static_cast<uint64_t>(pmc.PrivateUsage);
    }
    return 0;
}

uint64_t measure_peak_private_delta_bytes(const std::function<void()>& fn) {
    uint64_t baseline = get_process_private_bytes();
    std::atomic<bool> running(true);
    std::atomic<uint64_t> peak(baseline);
    std::thread sampler([&]() {
        while (running.load(std::memory_order_relaxed)) {
            uint64_t current = get_process_private_bytes();
            uint64_t old = peak.load(std::memory_order_relaxed);
            while (current > old && !peak.compare_exchange_weak(old, current, std::memory_order_relaxed)) {}
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
    });
    std::exception_ptr eptr;
    try {
        fn();
    } catch (...) {
        eptr = std::current_exception();
    }
    running.store(false, std::memory_order_relaxed);
    if (sampler.joinable()) sampler.join();
    uint64_t final_now = get_process_private_bytes();
    uint64_t old = peak.load(std::memory_order_relaxed);
    while (final_now > old && !peak.compare_exchange_weak(old, final_now, std::memory_order_relaxed)) {}
    uint64_t peak_value = peak.load(std::memory_order_relaxed);
    if (eptr) std::rethrow_exception(eptr);
    return (peak_value > baseline) ? (peak_value - baseline) : 0;
}

struct TimeStats {
    double avg;
    double min;
    double max;
};

TimeStats calculate_stats(const std::vector<long long>& times_ns, int divisor) {
    if (times_ns.empty() || divisor == 0) return {0.0, 0.0, 0.0};

    auto [min_it, max_it] = std::minmax_element(times_ns.begin(), times_ns.end());
    double sum = std::accumulate(times_ns.begin(), times_ns.end(), 0.0);

    return {
        (sum / times_ns.size()) / divisor,
        (double)(*min_it) / divisor,
        (double)(*max_it) / divisor
    };
}

void write_binary_file(const std::string& filename, const std::vector<uint8_t>& data) {
    std::ofstream outfile(filename, std::ios::binary);
    if (!outfile) {
        throw std::runtime_error("Could not open file for writing: " + filename);
    }
    outfile.write(reinterpret_cast<const char*>(data.data()), data.size());
}

std::vector<uint8_t> read_binary_file(const std::string& filename) {
    std::ifstream infile(filename, std::ios::binary | std::ios::ate);
    if (!infile) {
        throw std::runtime_error("Could not open file for reading: " + filename);
    }
    std::streamsize size = infile.tellg();
    infile.seekg(0, std::ios::beg);
    std::vector<uint8_t> buffer(size);
    infile.read(reinterpret_cast<char*>(buffer.data()), size);
    return buffer;
}

void cleanup_method_output(const std::string& output_dir, const std::string& algorithm_name) {
    std::filesystem::remove_all(output_dir + "/" + algorithm_name);
}

namespace ClusterLogic {
PreprocessorResult preprocessPageFromStrings(const std::vector<std::string>& csv_page, int& dim_ref);
}

std::vector<std::pair<size_t, size_t>> build_page_ranges(size_t row_count, size_t page_size) {
    if (page_size == 0) throw std::invalid_argument("Page size must be positive.");
    std::vector<std::pair<size_t, size_t>> ranges;
    for (size_t begin = 0; begin < row_count; begin += page_size) {
        ranges.emplace_back(begin, std::min(row_count, begin + page_size));
    }
    return ranges;
}

std::string write_page_csv_from_string_rows(const std::vector<std::vector<std::string>>& rows, const std::string& out_path) {
    std::ofstream out(out_path);
    if (!out.is_open()) throw std::runtime_error("Could not write page csv: " + out_path);
    for (const auto& row : rows) {
        for (size_t i = 0; i < row.size(); ++i) {
            if (i) out << ",";
            out << row[i];
        }
        out << "\n";
    }
    return out_path;
}

void verify_data_ordered(const std::vector<double>& original, const std::vector<double>& decoded, const std::string& col_name) {
    if (original.size() != decoded.size()) {
        std::cerr << "Verification failed for " << col_name << ": original size (" << original.size()
                  << ") != decoded size (" << decoded.size() << ")" << std::endl;
        throw std::runtime_error("Size mismatch during verification.");
    }
    constexpr double epsilon = 1e-6;
    for (size_t i = 0; i < original.size(); ++i) {
        bool error = std::isnan(original[i]) != std::isnan(decoded[i]) ||
                     (!std::isnan(original[i]) && std::abs(original[i] - decoded[i]) > epsilon);
        if (error) {
            std::cerr << "Verification failed for " << col_name << " at index " << i << ": original "
                      << std::fixed << std::setprecision(8) << original[i]
                      << " != decoded " << decoded[i] << std::endl;
            throw std::runtime_error("Value mismatch during verification.");
        }
    }
}

void verify_data_order_oblivious(std::vector<std::vector<double>>& original_rows, std::vector<std::vector<double>>& decoded_rows, const std::string& dataset_name) {
    if (original_rows.size() != decoded_rows.size()) {
        std::cerr << "Verification failed for " << dataset_name << ": original row count (" << original_rows.size()
                  << ") != decoded row count (" << decoded_rows.size() << ")" << std::endl;
        throw std::runtime_error("Row count mismatch during verification.");
    }
    if (original_rows.empty()) return;

    auto sorted_orig = original_rows;
    auto sorted_dec = decoded_rows;

    std::sort(sorted_orig.begin(), sorted_orig.end());
    std::sort(sorted_dec.begin(), sorted_dec.end());

    constexpr double epsilon = 1e-6;
    for (size_t i = 0; i < sorted_orig.size(); ++i) {
        if (sorted_orig[i].size() != sorted_dec[i].size()) {
            std::cerr << "Dimension mismatch at sorted row index " << i << std::endl;
            throw std::runtime_error("Data mismatch: Row dimension mismatch.");
        }

        for (size_t j = 0; j < sorted_orig[i].size(); ++j) {
            bool is_nan_mismatch = std::isnan(sorted_orig[i][j]) != std::isnan(sorted_dec[i][j]);
            bool is_value_mismatch = !std::isnan(sorted_orig[i][j]) && std::abs(sorted_orig[i][j] - sorted_dec[i][j]) > epsilon;

            if (is_nan_mismatch || is_value_mismatch) {
                 std::cerr << "Verification FAILED for " << dataset_name << " after sorting." << std::endl;
                 std::cerr << "Mismatch found at sorted row index " << i << ", column " << j << "." << std::endl;
                 std::cerr << "Original=" << sorted_orig[i][j] << ", Decoded=" << sorted_dec[i][j] << std::endl;
                 throw std::runtime_error("Data mismatch for order-oblivious algorithm.");
            }
        }
    }
}

int NUM_RUNS = 100;

void verify_rows_ordered(const std::vector<std::vector<double>>& original, const std::vector<std::vector<double>>& decoded, const std::string& dataset) {
    if (original.size() != decoded.size()) {
        throw std::runtime_error("Verification failed for " + dataset + ": row count mismatch.");
    }
    constexpr double eps = 1e-6;
    for (size_t i = 0; i < original.size(); ++i) {
        if (original[i].size() != decoded[i].size()) {
            throw std::runtime_error("Verification failed for " + dataset + ": dim mismatch.");
        }
        for (size_t j = 0; j < original[i].size(); ++j) {
            bool nan_mismatch = std::isnan(original[i][j]) != std::isnan(decoded[i][j]);
            bool val_mismatch = !std::isnan(original[i][j]) && std::abs(original[i][j] - decoded[i][j]) > eps;
            if (nan_mismatch || val_mismatch) {
                throw std::runtime_error("Verification failed for " + dataset + ": value mismatch.");
            }
        }
    }
}

int checked_row_count(size_t rows, int expected, const std::string& dataset) {
    if (rows == 0 || rows > static_cast<size_t>(std::numeric_limits<int>::max()) ||
        (expected > 0 && rows != static_cast<size_t>(expected))) {
        throw std::runtime_error(dataset + ": unexpected row count " + std::to_string(rows));
    }
    return static_cast<int>(rows);
}

void run_vortex_test(
    const std::string& dataset_name,
    int expected_dim,
    int expected_num_rows,
    const std::string& csv_file_path,
    const std::string& output_dir,
    SecondaryCompressor* sec_comp = nullptr
) {
    NoneCompressor default_none;
    if (!sec_comp) sec_comp = &default_none;

    Vortex naming_vortex;
    const std::string algorithm_name = naming_vortex.get_name() + "+Rle" + sec_comp->get_name();

    std::cout << "====================================================\n";
    std::cout << "Dataset: " << dataset_name << ", Method: " << algorithm_name << "\n";
    std::cout << "----------------------------------------------------\n";

    std::vector<std::vector<double>> original_rows = read_csv_rows(csv_file_path);
    const int effective_num_rows = checked_row_count(original_rows.size(), expected_num_rows, dataset_name);
    if (static_cast<int>(original_rows[0].size()) != expected_dim) {
        std::cerr << "Warning: Dimension mismatch for " << dataset_name << ". Skipping test." << std::endl;
        return;
    }

    long long original_size_bytes = static_cast<long long>(effective_num_rows) * expected_dim * 8LL;
    const auto page_ranges = build_page_ranges(static_cast<size_t>(effective_num_rows), PAGE_POINTS);
    std::vector<long long> all_compressed_sizes;
    std::vector<long long> all_encoding_times_ns;
    std::vector<long long> all_decoding_times_ns;
    std::vector<long long> all_peak_mem_bytes;

    for (int run = 0; run < NUM_RUNS; ++run) {
        std::string algo_output_dir = output_dir + "/" + algorithm_name;
        if (run == 0) std::filesystem::create_directories(algo_output_dir);
        long long total_compressed_size_bytes = 0;
        auto start_enc = std::chrono::high_resolution_clock::now();
        uint64_t peak_mem_delta = measure_peak_private_delta_bytes([&]() {
            for (size_t page_index = 0; page_index < page_ranges.size(); ++page_index) {
                const auto [begin, end] = page_ranges[page_index];
                const size_t page_rows_count = end - begin;
                std::vector<std::vector<double>> page_rows(
                    original_rows.begin() + static_cast<std::ptrdiff_t>(begin),
                    original_rows.begin() + static_cast<std::ptrdiff_t>(end)
                );
                Vortex page_vortex;
                Rle page_rle;
                std::vector<uint32_t> permutation = page_vortex.compute_permutation(page_rows);
                std::vector<std::vector<double>> reordered_columns(
                    expected_dim,
                    std::vector<double>(page_rows_count)
                );
                for (size_t r = 0; r < page_rows_count; ++r) {
                    const auto& reordered_row = page_rows[permutation[r]];
                    for (int c = 0; c < expected_dim; ++c) {
                        reordered_columns[c][r] = reordered_row[c];
                    }
                }
                std::string page_prefix = algo_output_dir + "/" + dataset_name
                    + "_page_" + std::to_string(page_index);
                for (int c = 0; c < expected_dim; ++c) {
                    std::vector<uint8_t> encoded = page_rle.encode(reordered_columns[c]);
                    std::vector<uint8_t> final_data = sec_comp->compress(encoded);
                    total_compressed_size_bytes += static_cast<long long>(final_data.size());
                    write_binary_file(page_prefix + "_col_" + std::to_string(c) + ".bin", final_data);
                }
                std::vector<double> permutation_as_double(page_rows_count);
                for (size_t r = 0; r < page_rows_count; ++r) {
                    permutation_as_double[r] = static_cast<double>(permutation[r]);
                }
                std::vector<uint8_t> encoded_perm = page_rle.encode(permutation_as_double);
                std::vector<uint8_t> final_perm = sec_comp->compress(encoded_perm);
                total_compressed_size_bytes += static_cast<long long>(final_perm.size());
                write_binary_file(page_prefix + "_perm.bin", final_perm);

                std::vector<uint8_t> meta(8);
                uint32_t rows_u32 = static_cast<uint32_t>(page_rows_count);
                uint32_t dim_u32 = static_cast<uint32_t>(expected_dim);
                meta[0] = static_cast<uint8_t>(rows_u32 & 0xFF);
                meta[1] = static_cast<uint8_t>((rows_u32 >> 8) & 0xFF);
                meta[2] = static_cast<uint8_t>((rows_u32 >> 16) & 0xFF);
                meta[3] = static_cast<uint8_t>((rows_u32 >> 24) & 0xFF);
                meta[4] = static_cast<uint8_t>(dim_u32 & 0xFF);
                meta[5] = static_cast<uint8_t>((dim_u32 >> 8) & 0xFF);
                meta[6] = static_cast<uint8_t>((dim_u32 >> 16) & 0xFF);
                meta[7] = static_cast<uint8_t>((dim_u32 >> 24) & 0xFF);
                total_compressed_size_bytes += static_cast<long long>(meta.size());
                write_binary_file(page_prefix + "_meta.bin", meta);
            }
        });
        auto end_enc = std::chrono::high_resolution_clock::now();

        std::chrono::high_resolution_clock::duration verify_time{};
        auto start_dec = std::chrono::high_resolution_clock::now();
        for (size_t page_index = 0; page_index < page_ranges.size(); ++page_index) {
            const auto [begin, end] = page_ranges[page_index];
            const size_t page_rows_count = end - begin;
            const std::string page_prefix = algo_output_dir + "/" + dataset_name
                + "_page_" + std::to_string(page_index);
            std::vector<uint8_t> meta_in = read_binary_file(page_prefix + "_meta.bin");
            if (meta_in.size() != 8) throw std::runtime_error("Invalid Vortex meta file.");
            uint32_t rows_read = static_cast<uint32_t>(meta_in[0]) |
                                 (static_cast<uint32_t>(meta_in[1]) << 8) |
                                 (static_cast<uint32_t>(meta_in[2]) << 16) |
                                 (static_cast<uint32_t>(meta_in[3]) << 24);
            uint32_t dim_read = static_cast<uint32_t>(meta_in[4]) |
                                (static_cast<uint32_t>(meta_in[5]) << 8) |
                                (static_cast<uint32_t>(meta_in[6]) << 16) |
                                (static_cast<uint32_t>(meta_in[7]) << 24);
            if (rows_read != page_rows_count || dim_read != static_cast<uint32_t>(expected_dim)) {
                throw std::runtime_error("Vortex page meta mismatch during decode.");
            }

            Rle page_rle;
            std::vector<std::vector<double>> decoded_columns;
            decoded_columns.reserve(expected_dim);
            for (int c = 0; c < expected_dim; ++c) {
                std::vector<uint8_t> encoded_column = sec_comp->decompress(
                    read_binary_file(page_prefix + "_col_" + std::to_string(c) + ".bin")
                );
                decoded_columns.push_back(page_rle.decode(
                    encoded_column
                ));
            }
            std::vector<uint8_t> encoded_permutation = sec_comp->decompress(
                read_binary_file(page_prefix + "_perm.bin")
            );
            std::vector<double> decoded_perm_as_double = page_rle.decode(
                encoded_permutation
            );
            if (decoded_perm_as_double.size() != page_rows_count) {
                throw std::runtime_error("Decoded Vortex page permutation size mismatch.");
            }
            std::vector<uint32_t> decoded_perm(page_rows_count);
            for (size_t r = 0; r < page_rows_count; ++r) {
                double pv = decoded_perm_as_double[r];
                uint32_t pi = static_cast<uint32_t>(std::llround(pv));
                if (pi >= page_rows_count || std::abs(pv - static_cast<double>(pi)) > 1e-9) {
                    throw std::runtime_error("Decoded Vortex page permutation value is invalid.");
                }
                decoded_perm[r] = pi;
            }
            std::vector<std::vector<double>> restored_rows(
                page_rows_count,
                std::vector<double>(expected_dim)
            );
            for (size_t r = 0; r < page_rows_count; ++r) {
                std::vector<double> reordered_row(expected_dim);
                for (int c = 0; c < expected_dim; ++c) {
                    if (decoded_columns[c].size() != page_rows_count) {
                        throw std::runtime_error("Decoded Vortex page column size mismatch.");
                    }
                    reordered_row[c] = decoded_columns[c][r];
                }
                restored_rows[decoded_perm[r]] = std::move(reordered_row);
            }
            {
                const auto check_start = std::chrono::high_resolution_clock::now();
                std::vector<std::vector<double>> original_page(
                    original_rows.begin() + static_cast<std::ptrdiff_t>(begin),
                    original_rows.begin() + static_cast<std::ptrdiff_t>(end)
                );
                verify_rows_ordered(original_page, restored_rows, dataset_name + " page_" + std::to_string(page_index));
                verify_time += std::chrono::high_resolution_clock::now() - check_start;
            }
        }
        auto end_dec = std::chrono::high_resolution_clock::now();

        if (run == 0) {
            std::cout << "Verification successful across " << page_ranges.size() << " independent pages!" << std::endl;
        }

        all_compressed_sizes.push_back(total_compressed_size_bytes);
        all_encoding_times_ns.push_back(std::chrono::duration_cast<std::chrono::nanoseconds>(end_enc - start_enc).count());
        all_decoding_times_ns.push_back(std::chrono::duration_cast<std::chrono::nanoseconds>(end_dec - start_dec - verify_time).count());
        all_peak_mem_bytes.push_back(static_cast<long long>(peak_mem_delta));
    }

    double avg_compressed_size = std::accumulate(all_compressed_sizes.begin(), all_compressed_sizes.end(), 0.0) / NUM_RUNS;
    TimeStats enc_stats = calculate_stats(all_encoding_times_ns, effective_num_rows);
    TimeStats dec_stats = calculate_stats(all_decoding_times_ns, effective_num_rows);
    double compression_ratio = avg_compressed_size > 0 ? static_cast<double>(original_size_bytes) / avg_compressed_size : 0.0;
    double avg_peak_mem = std::accumulate(all_peak_mem_bytes.begin(), all_peak_mem_bytes.end(), 0.0) / NUM_RUNS;

    std::cout << std::fixed << std::setprecision(4);
    std::cout << "Compression Ratio:     " << compression_ratio << "\n";
    std::cout << std::setprecision(2);
    std::cout << "Encoding (ns/row):     " << enc_stats.avg << "\n";
    std::cout << "Decoding (ns/row):     " << dec_stats.avg << "\n";
    std::cout << "Peak Encode Memory:    " << avg_peak_mem << " bytes\n";
    std::cout << "====================================================\n" << std::endl;

    log_result_to_csv(dataset_name, algorithm_name, expected_dim, effective_num_rows, original_size_bytes, avg_compressed_size,
                      enc_stats.avg, enc_stats.min, enc_stats.max,
                      dec_stats.avg, dec_stats.min, dec_stats.max);
    log_memory_to_csv(dataset_name, algorithm_name, effective_num_rows, avg_peak_mem);
    cleanup_method_output(output_dir, algorithm_name);
}

template<typename Compressor>
void run_columnar_encoder_test(
    const std::string& dataset_name,
    int expected_dim,
    int expected_num_rows,
    const std::string& csv_file_path,
    const std::string& output_dir,
    SecondaryCompressor* sec_comp = nullptr
) {

    NoneCompressor default_none;
    if (!sec_comp) sec_comp = &default_none;

    Compressor naming_compressor;
    std::string algorithm_name = naming_compressor.get_name() + sec_comp->get_name();

    std::cout << "====================================================\n";
    std::cout << "Dataset: " << dataset_name << ".csv, Method: " << algorithm_name << "\n";
    std::cout << "----------------------------------------------------\n";

    std::vector<long long> all_compressed_sizes, all_encoding_times_ns, all_decoding_times_ns, all_peak_mem_bytes;

    std::vector<std::vector<double>> all_columns = read_csv_columns(csv_file_path);
    if (all_columns.size() != static_cast<size_t>(expected_dim) || all_columns.empty())
        throw std::runtime_error(dataset_name + ": unexpected column count");
    const int effective_num_rows = checked_row_count(all_columns.front().size(), expected_num_rows, dataset_name);
    for (const auto& column : all_columns) {
        if (column.size() != all_columns.front().size()) throw std::runtime_error(dataset_name + ": ragged CSV");
    }
    long long original_size_bytes = (long long)effective_num_rows * expected_dim * sizeof(double);
    const auto page_ranges = build_page_ranges(static_cast<size_t>(effective_num_rows), PAGE_POINTS);

    for (int run = 0; run < NUM_RUNS; ++run) {
        long long total_compressed_size_bytes = 0;

        std::string algo_output_dir = output_dir + "/" + algorithm_name;
        if(run == 0) std::filesystem::create_directories(algo_output_dir);
        auto start_full_encode = std::chrono::high_resolution_clock::now();
        uint64_t peak_mem_delta = measure_peak_private_delta_bytes([&]() {
            for (size_t page_index = 0; page_index < page_ranges.size(); ++page_index) {
                const auto [begin, end] = page_ranges[page_index];
                for (size_t column_index = 0; column_index < all_columns.size(); ++column_index) {
                    std::vector<double> page(
                        all_columns[column_index].begin() + static_cast<std::ptrdiff_t>(begin),
                        all_columns[column_index].begin() + static_cast<std::ptrdiff_t>(end)
                    );
                    Compressor page_compressor;
                    std::vector<uint8_t> primary = page_compressor.encode(page);
                    std::vector<uint8_t> final_data = sec_comp->compress(primary);
                    total_compressed_size_bytes += final_data.size();
                    std::string compressed_filename = algo_output_dir + "/" + dataset_name
                        + "_page_" + std::to_string(page_index)
                        + "_col_" + std::to_string(column_index) + ".bin";
                    write_binary_file(compressed_filename, final_data);
                }
            }
        });
        auto end_full_encode = std::chrono::high_resolution_clock::now();

        std::chrono::high_resolution_clock::duration verify_time{};
        auto start_full_decode = std::chrono::high_resolution_clock::now();
        for (size_t page_index = 0; page_index < page_ranges.size(); ++page_index) {
            const auto [begin, end] = page_ranges[page_index];
            for (size_t column_index = 0; column_index < all_columns.size(); ++column_index) {
                std::string compressed_filename = algo_output_dir + "/" + dataset_name
                    + "_page_" + std::to_string(page_index)
                    + "_col_" + std::to_string(column_index) + ".bin";
                auto file_data = read_binary_file(compressed_filename);
                auto primary_data = sec_comp->decompress(file_data);
                Compressor page_compressor;
                auto decoded_page = page_compressor.decode(primary_data);
                {
                    const auto check_start = std::chrono::high_resolution_clock::now();
                    std::vector<double> original_page(
                        all_columns[column_index].begin() + static_cast<std::ptrdiff_t>(begin),
                        all_columns[column_index].begin() + static_cast<std::ptrdiff_t>(end)
                    );
                    verify_data_ordered(
                        original_page,
                        decoded_page,
                        algorithm_name + " page_" + std::to_string(page_index)
                            + " col_" + std::to_string(column_index)
                    );
                    verify_time += std::chrono::high_resolution_clock::now() - check_start;
                }
            }
        }
        auto end_full_decode = std::chrono::high_resolution_clock::now();

        if (run == 0) {
            std::cout << "Verification successful across " << page_ranges.size() << " independent pages!" << std::endl;
        }

        all_compressed_sizes.push_back(total_compressed_size_bytes);
        all_encoding_times_ns.push_back(std::chrono::duration_cast<std::chrono::nanoseconds>(end_full_encode - start_full_encode).count());
        all_decoding_times_ns.push_back(std::chrono::duration_cast<std::chrono::nanoseconds>(end_full_decode - start_full_decode - verify_time).count());
        all_peak_mem_bytes.push_back(static_cast<long long>(peak_mem_delta));
    }

    double avg_compressed_size = std::accumulate(all_compressed_sizes.begin(), all_compressed_sizes.end(), 0.0) / NUM_RUNS;
    TimeStats enc_stats = calculate_stats(all_encoding_times_ns, effective_num_rows);
    TimeStats dec_stats = calculate_stats(all_decoding_times_ns, effective_num_rows);
    double avg_peak_mem = std::accumulate(all_peak_mem_bytes.begin(), all_peak_mem_bytes.end(), 0.0) / NUM_RUNS;

    double avg_bytes_per_point = avg_compressed_size / ((double)effective_num_rows * expected_dim);

    std::cout << std::fixed << std::setprecision(2);
    std::cout << "Total Byte Cost:       " << avg_compressed_size << " bytes\n";
    std::cout << "Bytes per point:       " << avg_bytes_per_point << "\n";
    std::cout << "Enc (ns/pt): Avg=" << enc_stats.avg << ", Min=" << enc_stats.min << ", Max=" << enc_stats.max << "\n";
    std::cout << "Dec (ns/pt): Avg=" << dec_stats.avg << ", Min=" << dec_stats.min << ", Max=" << dec_stats.max << "\n";
    std::cout << "Peak Encode Memory:    " << avg_peak_mem << " bytes\n";
    std::cout << "====================================================\n" << std::endl;

    log_result_to_csv(dataset_name, algorithm_name, expected_dim, effective_num_rows, original_size_bytes, avg_compressed_size,
                      enc_stats.avg, enc_stats.min, enc_stats.max,
                      dec_stats.avg, dec_stats.min, dec_stats.max);
    log_memory_to_csv(dataset_name, algorithm_name, effective_num_rows, avg_peak_mem);
    cleanup_method_output(output_dir, algorithm_name);
}

void run_multidim_reger_test(
    const std::string& dataset_name, int expected_dim, int expected_num_rows,
    const std::string& csv_file_path, const std::string& output_dir,
    SecondaryCompressor* sec_comp = nullptr
) {
    NoneCompressor default_none;
    if (!sec_comp) sec_comp = &default_none;

    Reger compressor;
    std::string algorithm_name = compressor.get_name() + sec_comp->get_name();

    std::cout << "====================================================\n";
    std::cout << "Dataset: " << dataset_name << ", Method: " << algorithm_name << " (Multi-dim)\n";
    std::cout << "----------------------------------------------------\n";

    std::vector<long long> all_compressed_sizes, all_encoding_times_ns, all_decoding_times_ns, all_peak_mem_bytes;

    std::vector<std::vector<std::string>> str_rows = read_csv_rows_as_strings(csv_file_path);
    const int effective_num_rows = checked_row_count(str_rows.size(), expected_num_rows, dataset_name);
    long long original_size_bytes = (long long)effective_num_rows * expected_dim * sizeof(double);
    const auto page_ranges = build_page_ranges(static_cast<size_t>(effective_num_rows), PAGE_POINTS);
    std::vector<std::vector<double>> original_rows = read_csv_rows(csv_file_path);
    checked_row_count(original_rows.size(), effective_num_rows, dataset_name);

    for (int run = 0; run < NUM_RUNS; ++run) {
        long long total_compressed_size_bytes = 0;
        std::string algo_output_dir = output_dir + "/" + algorithm_name;
        if(run == 0) std::filesystem::create_directories(algo_output_dir);
        auto start_full_encode = std::chrono::high_resolution_clock::now();
        uint64_t peak_mem_delta = measure_peak_private_delta_bytes([&]() {
            for (size_t page_index = 0; page_index < page_ranges.size(); ++page_index) {
                const auto [begin, end] = page_ranges[page_index];
                const int page_row_count = static_cast<int>(end - begin);
                const int num_cols = static_cast<int>(str_rows[begin].size());
                std::vector<std::string> page_lines;
                page_lines.reserve(static_cast<size_t>(page_row_count));
                for (size_t row_index = begin; row_index < end; ++row_index) {
                    std::ostringstream line;
                    for (size_t column_index = 0; column_index < str_rows[row_index].size(); ++column_index) {
                        if (column_index > 0) line << ',';
                        line << str_rows[row_index][column_index];
                    }
                    page_lines.push_back(line.str());
                }

                int preprocessed_dim = num_cols;
                PreprocessorResult preprocessed = ClusterLogic::preprocessPageFromStrings(page_lines, preprocessed_dim);
                if (!preprocessed.data || preprocessed.data->num_rows != page_row_count || preprocessed.data->dim != num_cols) {
                    throw std::runtime_error("Reger preprocessing returned an unexpected page shape");
                }
                std::vector<double> scaling_factors(num_cols);
                for (int j = 0; j < num_cols; ++j) {
                    scaling_factors[j] = std::pow(10.0, preprocessed.max_decimal_places[j]);
                }
                std::vector<std::vector<int64_t>> scaled_rows(page_row_count, std::vector<int64_t>(num_cols));
                for (int i = 0; i < page_row_count; ++i) {
                    for (int j = 0; j < num_cols; ++j) {
                        const __int128 restored = static_cast<__int128>(preprocessed.data->columns[j][i])
                            + static_cast<__int128>(preprocessed.min_values[j]);
                        if (restored < std::numeric_limits<int64_t>::min()
                            || restored > std::numeric_limits<int64_t>::max()) {
                            throw std::out_of_range("Reger scaled value exceeds int64 range");
                        }
                        scaled_rows[i][j] = static_cast<int64_t>(restored);
                    }
                }
                Reger page_compressor;
                std::vector<uint8_t> primary = page_compressor.encode_multidim(scaled_rows, scaling_factors);
                std::vector<uint8_t> compressed_data = sec_comp->compress(primary);
                total_compressed_size_bytes += static_cast<long long>(compressed_data.size());
                std::string filename = algo_output_dir + "/" + dataset_name
                    + "_page_" + std::to_string(page_index) + ".bin";
                write_binary_file(filename, compressed_data);
            }
        });
        auto end_full_encode = std::chrono::high_resolution_clock::now();

        std::chrono::high_resolution_clock::duration verify_time{};
        auto start_full_decode = std::chrono::high_resolution_clock::now();
        for (size_t page_index = 0; page_index < page_ranges.size(); ++page_index) {
            const auto [begin, end] = page_ranges[page_index];
            std::string filename = algo_output_dir + "/" + dataset_name
                + "_page_" + std::to_string(page_index) + ".bin";
            auto primary_restored = sec_comp->decompress(read_binary_file(filename));
            Reger page_compressor;
            auto [decoded_scaled_rows, decoded_factors] = page_compressor.decode_multidim(primary_restored);

            std::vector<std::vector<double>> decoded_rows;
            if (!decoded_scaled_rows.empty()) {
                decoded_rows.resize(decoded_scaled_rows.size(), std::vector<double>(decoded_scaled_rows[0].size()));
                for (size_t i = 0; i < decoded_scaled_rows.size(); ++i) {
                    for (size_t j = 0; j < decoded_scaled_rows[i].size(); ++j) {
                        decoded_rows[i][j] = static_cast<double>(decoded_scaled_rows[i][j]) / decoded_factors[j];
                    }
                }
            }
            {
                const auto check_start = std::chrono::high_resolution_clock::now();
                std::vector<std::vector<double>> original_page(
                    original_rows.begin() + static_cast<std::ptrdiff_t>(begin),
                    original_rows.begin() + static_cast<std::ptrdiff_t>(end)
                );
                verify_data_order_oblivious(
                    original_page,
                    decoded_rows,
                    dataset_name + " page_" + std::to_string(page_index)
                );
                verify_time += std::chrono::high_resolution_clock::now() - check_start;
            }
        }
        auto end_full_decode = std::chrono::high_resolution_clock::now();

        if (run == 0) {
            std::cout << "Verification successful across " << page_ranges.size() << " independent pages!\n";
        }

        all_compressed_sizes.push_back(total_compressed_size_bytes);
        all_encoding_times_ns.push_back(std::chrono::duration_cast<std::chrono::nanoseconds>(end_full_encode - start_full_encode).count());
        all_decoding_times_ns.push_back(std::chrono::duration_cast<std::chrono::nanoseconds>(end_full_decode - start_full_decode - verify_time).count());
        all_peak_mem_bytes.push_back(static_cast<long long>(peak_mem_delta));
    }

    double avg_compressed_size = std::accumulate(all_compressed_sizes.begin(), all_compressed_sizes.end(), 0.0) / NUM_RUNS;
    TimeStats enc_stats = calculate_stats(all_encoding_times_ns, effective_num_rows);
    TimeStats dec_stats = calculate_stats(all_decoding_times_ns, effective_num_rows);
    double avg_peak_mem = std::accumulate(all_peak_mem_bytes.begin(), all_peak_mem_bytes.end(), 0.0) / NUM_RUNS;

    double avg_bytes_per_point = avg_compressed_size / ((double)effective_num_rows * expected_dim);

    std::cout << std::fixed << std::setprecision(2);
    std::cout << "Total Byte Cost:       " << avg_compressed_size << " bytes\n";
    std::cout << "Bytes per point:       " << avg_bytes_per_point << "\n";
    std::cout << "Enc (ns/row): Avg=" << enc_stats.avg << ", Min=" << enc_stats.min << ", Max=" << enc_stats.max << "\n";
    std::cout << "Dec (ns/row): Avg=" << dec_stats.avg << ", Min=" << dec_stats.min << ", Max=" << dec_stats.max << "\n";
    std::cout << "Peak Encode Memory:    " << avg_peak_mem << " bytes\n";
    std::cout << "====================================================\n\n";

    log_result_to_csv(dataset_name, algorithm_name, expected_dim, effective_num_rows, original_size_bytes, avg_compressed_size,
                      enc_stats.avg, enc_stats.min, enc_stats.max,
                      dec_stats.avg, dec_stats.min, dec_stats.max);
    log_memory_to_csv(dataset_name, algorithm_name, effective_num_rows, avg_peak_mem);
    cleanup_method_output(output_dir, algorithm_name);
}

template<typename ClusterCompressor>
void run_cluster_encoder_test(
    const std::string& dataset_name, int dim, int num_rows,
    const std::string& csv_file_path, const std::string& output_dir,
    SecondaryCompressor* sec_comp = nullptr
) {
    NoneCompressor default_none;
    if (!sec_comp) sec_comp = &default_none;
    ClusterCompressor compressor;
    std::string algorithm_name = compressor.get_name() + sec_comp->get_name();

    std::cout << "====================================================\n";
    std::cout << "Dataset: " << dataset_name << ", Method: " << algorithm_name << " (Multi-dim)\n";
    std::cout << "----------------------------------------------------\n";

    std::vector<long long> all_compressed_sizes, all_encoding_times_ns, all_decoding_times_ns, all_peak_mem_bytes;
    std::vector<std::vector<std::string>> page_rows_str = read_csv_rows_as_strings(csv_file_path);
    const int effective_num_rows = checked_row_count(page_rows_str.size(), num_rows, dataset_name);
    const long long original_size_bytes = static_cast<long long>(effective_num_rows) * dim * sizeof(double);
    constexpr int k = 100, page_size = PAGE_POINTS, pack_size = 10, block_size = 10;
    const std::string cache_dir = output_dir + "/_page_cache";
    std::filesystem::create_directories(cache_dir);
    const auto page_ranges = build_page_ranges(static_cast<size_t>(effective_num_rows), static_cast<size_t>(page_size));
    std::vector<std::string> independent_page_paths;
    independent_page_paths.reserve(page_ranges.size());
    for (size_t page_index = 0; page_index < page_ranges.size(); ++page_index) {
        const auto [begin, end] = page_ranges[page_index];
        std::vector<std::vector<std::string>> independent_page(
            page_rows_str.begin() + static_cast<std::ptrdiff_t>(begin),
            page_rows_str.begin() + static_cast<std::ptrdiff_t>(end)
        );
        std::string independent_page_path = cache_dir + "/" + dataset_name
            + "_cluster_page_" + std::to_string(page_index) + ".csv";
        write_page_csv_from_string_rows(independent_page, independent_page_path);
        independent_page_paths.push_back(std::move(independent_page_path));
    }

    page_rows_str.clear();
    const std::string algo_output_dir = output_dir + "/" + algorithm_name;
    std::filesystem::create_directories(algo_output_dir);
    for (int run = 0; run < NUM_RUNS; ++run) {
        long long total_compressed_size_bytes = 0;
        auto start_full_encode = std::chrono::high_resolution_clock::now();
        uint64_t peak_mem_delta = measure_peak_private_delta_bytes([&]() {
            for (size_t page_index = 0; page_index < independent_page_paths.size(); ++page_index) {
                ClusterCompressor page_compressor;
                int mutable_dim = dim;
                auto primary = page_compressor.encode_multidim(
                    independent_page_paths[page_index], mutable_dim, k, page_size, pack_size, block_size
                );
                auto final_data = sec_comp->compress(primary);
                total_compressed_size_bytes += static_cast<long long>(final_data.size());
                std::string filename = algo_output_dir + "/" + dataset_name
                    + "_page_" + std::to_string(page_index) + ".bin";
                write_binary_file(filename, final_data);
            }
        });
        auto end_full_encode = std::chrono::high_resolution_clock::now();
        std::chrono::high_resolution_clock::duration verify_time{};
        auto start_full_decode = std::chrono::high_resolution_clock::now();
        for (size_t page_index = 0; page_index < independent_page_paths.size(); ++page_index) {
            std::string filename = algo_output_dir + "/" + dataset_name
                + "_page_" + std::to_string(page_index) + ".bin";
            auto primary_data_restored = sec_comp->decompress(read_binary_file(filename));
            ClusterCompressor page_compressor;
            auto decoded_rows = page_compressor.decode_multidim(primary_data_restored);
            {
                const auto check_start = std::chrono::high_resolution_clock::now();
                auto original_page = read_csv_rows(independent_page_paths[page_index]);
                verify_data_order_oblivious(
                    original_page,
                    decoded_rows,
                    dataset_name + " page_" + std::to_string(page_index)
                );
                verify_time += std::chrono::high_resolution_clock::now() - check_start;
            }
        }
        auto end_full_decode = std::chrono::high_resolution_clock::now();

        if (run == 0) {
            std::cout << "Verification successful across " << independent_page_paths.size()
                      << " independent pages!\n";
        }
        all_compressed_sizes.push_back(total_compressed_size_bytes);
        all_encoding_times_ns.push_back(
            std::chrono::duration_cast<std::chrono::nanoseconds>(end_full_encode - start_full_encode).count()
        );
        all_decoding_times_ns.push_back(
            std::chrono::duration_cast<std::chrono::nanoseconds>(end_full_decode - start_full_decode - verify_time).count()
        );
        all_peak_mem_bytes.push_back(static_cast<long long>(peak_mem_delta));
    }

    double avg_compressed_size = std::accumulate(
        all_compressed_sizes.begin(), all_compressed_sizes.end(), 0.0
    ) / NUM_RUNS;
    TimeStats enc_stats = calculate_stats(all_encoding_times_ns, effective_num_rows);
    TimeStats dec_stats = calculate_stats(all_decoding_times_ns, effective_num_rows);
    double avg_peak_mem = std::accumulate(
        all_peak_mem_bytes.begin(), all_peak_mem_bytes.end(), 0.0
    ) / NUM_RUNS;
    double avg_bytes_per_point = avg_compressed_size / ((double)effective_num_rows * dim);

    std::cout << std::fixed << std::setprecision(2);
    std::cout << "Total Byte Cost:       " << avg_compressed_size << " bytes\n";
    std::cout << "Bytes per point:       " << avg_bytes_per_point << "\n";
    std::cout << "Enc (ns/row): Avg=" << enc_stats.avg << ", Min=" << enc_stats.min << ", Max=" << enc_stats.max << "\n";
    std::cout << "Dec (ns/row): Avg=" << dec_stats.avg << ", Min=" << dec_stats.min << ", Max=" << dec_stats.max << "\n";
    std::cout << "Peak Encode Memory:    " << avg_peak_mem << " bytes\n";
    std::cout << "====================================================\n\n";

    log_result_to_csv(
        dataset_name, algorithm_name, dim, effective_num_rows,
        original_size_bytes, avg_compressed_size,
        enc_stats.avg, enc_stats.min, enc_stats.max,
        dec_stats.avg, dec_stats.min, dec_stats.max
    );
    log_memory_to_csv(dataset_name, algorithm_name, effective_num_rows, avg_peak_mem);
    cleanup_method_output(output_dir, algorithm_name);
    for (const auto& path : independent_page_paths) std::filesystem::remove(path);
}

void log_progress(const std::string& msg) {
    auto now = std::chrono::system_clock::now();
    std::time_t t = std::chrono::system_clock::to_time_t(now);
    std::tm tmv{};
    localtime_s(&tmv, &t);
    std::cout << "[" << std::put_time(&tmv, "%H:%M:%S") << "] " << msg << std::endl;
}

int write_first_k_columns_csv(
    const std::string& source_csv_path,
    const std::string& out_csv_path,
    int k
) {
    auto rows = read_csv_rows_as_strings(source_csv_path);
    std::ofstream out(out_csv_path);
    if (!out.is_open()) throw std::runtime_error("Cannot write reduced csv: " + out_csv_path);
    int row_count = 0;
    for (const auto& row : rows) {
        if (row.empty()) continue;
        int take = std::min(k, static_cast<int>(row.size()));
        for (int i = 0; i < take; ++i) {
            if (i) out << ",";
            out << row[i];
        }
        for (int i = take; i < k; ++i) {
            if (i) out << ",";
            out << "0";
        }
        out << "\n";
        row_count++;
    }
    return row_count;
}

void run_dimensionality_impact_experiment(
    const std::string& file_root,
    const std::string& output_dir,
    const std::vector<std::string>& datasets,
    const std::vector<int>& dims
) {
    init_results_csv(output_dir + "/dimensionality_raw_results.csv");
    currentScenario = "dimensionality";
    size_t start_idx = loggedResults.size();
    std::string cache_dir = output_dir + "/_dim_cache";
    std::filesystem::create_directories(cache_dir);
    NoneCompressor none_comp;

    auto safe_run = [&](const std::string& method_name, const std::function<void()>& fn) {
        try {
            fn();
        } catch (const std::exception& e) {
            std::cerr << "Method failed [" << method_name << "]: " << e.what() << std::endl;
        } catch (...) {
            std::cerr << "Method failed [" << method_name << "]: unknown error" << std::endl;
        }
    };

    for (size_t i = 0; i < datasets.size(); ++i) {
        if (dims[i] <= 1) continue;
        std::string src = file_root + datasets[i] + ".csv";
        int max_k = std::min(5, dims[i]);
        for (int k = 1; k <= max_k; ++k) {
            std::string reduced_path = cache_dir + "/" + datasets[i] + "_first" + std::to_string(k) + ".csv";
            int rows = write_first_k_columns_csv(src, reduced_path, k);
            if (rows <= 0) continue;
            log_progress("DIM START dataset=" + datasets[i] + " k=" + std::to_string(k));
            safe_run("Chimp", [&]() { run_columnar_encoder_test<Chimp>(datasets[i], k, rows, reduced_path, output_dir, &none_comp); });
            safe_run("Elf", [&]() { run_columnar_encoder_test<Elf>(datasets[i], k, rows, reduced_path, output_dir, &none_comp); });
            safe_run("Gorilla", [&]() { run_columnar_encoder_test<Gorilla>(datasets[i], k, rows, reduced_path, output_dir, &none_comp); });
            safe_run("Rle", [&]() { run_columnar_encoder_test<Rle>(datasets[i], k, rows, reduced_path, output_dir, &none_comp); });
            safe_run("Huffman", [&]() { run_columnar_encoder_test<Huffman>(datasets[i], k, rows, reduced_path, output_dir, &none_comp); });
            safe_run("ALP", [&]() { run_columnar_encoder_test<Alp>(datasets[i], k, rows, reduced_path, output_dir, &none_comp); });
            safe_run("Reger", [&]() { run_multidim_reger_test(datasets[i], k, rows, reduced_path, output_dir, &none_comp); });
            safe_run("KCluster", [&]() { run_cluster_encoder_test<KCluster>(datasets[i], k, rows, reduced_path, output_dir, &none_comp); });
            safe_run("ACluster", [&]() { run_cluster_encoder_test<ACluster>(datasets[i], k, rows, reduced_path, output_dir, &none_comp); });
            safe_run("Vortex+Rle", [&]() { run_vortex_test(datasets[i], k, rows, reduced_path, output_dir); });
            std::filesystem::remove(reduced_path);
            log_progress("DIM DONE  dataset=" + datasets[i] + " k=" + std::to_string(k));
        }
    }

    std::ofstream per_dataset(output_dir + "/dimensionality_by_dataset.csv");
    per_dataset << "Dataset,UsedDims,Algorithm,CompressionRatio,EncTime_ns_per_row,DecTime_ns_per_row\n";

    std::map<std::string, std::vector<LoggedResultRecord>> grouped;
    for (size_t i = start_idx; i < loggedResults.size(); ++i) {
        const auto& r = loggedResults[i];
        if (r.scenario != "dimensionality") continue;
        per_dataset << r.dataset << "," << r.dim << "," << r.algorithm << ","
                    << std::fixed << std::setprecision(4) << r.compression_ratio << ","
                    << std::setprecision(2) << r.enc_avg_ns << "," << r.dec_avg_ns << "\n";
        grouped[std::to_string(r.dim) + "|" + r.algorithm].push_back(r);
    }
    per_dataset.flush();

    std::ofstream cross_avg(output_dir + "/dimensionality_cross_dataset_avg.csv");
    cross_avg << "UsedDims,Algorithm,AvgCompressionRatio,AvgEncTime_ns_per_row,AvgDecTime_ns_per_row\n";
    for (const auto& kv : grouped) {
        const auto& vec = kv.second;
        double sum_ratio = 0.0, sum_enc = 0.0, sum_dec = 0.0;
        for (const auto& r : vec) {
            sum_ratio += r.compression_ratio;
            sum_enc += r.enc_avg_ns;
            sum_dec += r.dec_avg_ns;
        }
        double n = vec.empty() ? 1.0 : static_cast<double>(vec.size());
        size_t split = kv.first.find('|');
        std::string dim_str = kv.first.substr(0, split);
        std::string algo = kv.first.substr(split + 1);
        cross_avg << dim_str << "," << algo << ","
                  << std::fixed << std::setprecision(4) << (sum_ratio / n) << ","
                  << std::setprecision(2) << (sum_enc / n) << "," << (sum_dec / n) << "\n";
    }
    cross_avg.flush();
    std::filesystem::remove_all(cache_dir);
}

template void run_columnar_encoder_test<Chimp>(const std::string&, int, int, const std::string&, const std::string&, SecondaryCompressor*);
template void run_columnar_encoder_test<Elf>(const std::string&, int, int, const std::string&, const std::string&, SecondaryCompressor*);
template void run_columnar_encoder_test<Gorilla>(const std::string&, int, int, const std::string&, const std::string&, SecondaryCompressor*);
template void run_columnar_encoder_test<Rle>(const std::string&, int, int, const std::string&, const std::string&, SecondaryCompressor*);
template void run_columnar_encoder_test<Huffman>(const std::string&, int, int, const std::string&, const std::string&, SecondaryCompressor*);
template void run_columnar_encoder_test<Alp>(const std::string&, int, int, const std::string&, const std::string&, SecondaryCompressor*);
template void run_cluster_encoder_test<KCluster>(const std::string&, int, int, const std::string&, const std::string&, SecondaryCompressor*);
template void run_cluster_encoder_test<ACluster>(const std::string&, int, int, const std::string&, const std::string&, SecondaryCompressor*);
template void run_cluster_encoder_test<KClusterKMeans>(const std::string&, int, int, const std::string&, const std::string&, SecondaryCompressor*);

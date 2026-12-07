#include "index_reads.h"

#include <chrono>
#include <limits>

#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <stdexcept>

using std::cout;
using std::endl;
using std::vector;
using std::list;
using std::pair;
using std::string;
using std::ofstream;
using std::ifstream;
using std::array;
using robin_hood::unordered_map;
using namespace std::chrono;



//to compress sequencing data, reads and kmers are represented by vectors of bool (encapsulated in Sequence)

//function parsing all the reads present in the file
void parse_reads(
    std::string fileReads,
    std::vector<std::vector<long long int>>& readClouds,
    std::vector<Read>& allreads,
    robin_hood::unordered_map<std::string, long int>& tagIDs,
    int min_length,
    bool verbose)
{
    const auto started = std::chrono::steady_clock::now();
    const char format = sequence_format(fileReads);

    std::ifstream input_file;
    boost::iostreams::filtering_istream in;
    open_sequence_input(fileReads, input_file, in);

    long long int sequence_id = 0;
    long long int skipped_reads = 0;
    std::string previous_key;
    std::string tag;
    std::string line;
    std::vector<std::string> buffer;

    const auto parse_record = [&]() {
        if (buffer.empty()) {
            return;
        }
        if (!to_deconvolve(buffer, format, min_length, tag)) {
            ++skipped_reads;
            return;
        }

        const auto key = mate_key(buffer[0], format);
        if (sequence_id > 0 && key == previous_key) {
            allreads.back().sequence_paired = buffer[1];
            return;
        }

        const auto existing_tag = tagIDs.find(tag);
        long int tag_id;
        if (existing_tag == tagIDs.end()) {
            const auto next_id = readClouds.size();
            if (next_id > std::numeric_limits<BarcodeId>::max() ||
                next_id > std::numeric_limits<long int>::max()) {
                throw std::overflow_error("Too many distinct barcodes for the k-mer index");
            }
            tag_id = static_cast<long int>(next_id);
            tagIDs[tag] = tag_id;
            readClouds.push_back({sequence_id});
        } else {
            tag_id = existing_tag->second;
            readClouds[tag_id].push_back(sequence_id);
        }

        Read read;
        read.sequence = buffer[1];
        read.barcode = static_cast<BarcodeId>(tag_id);
        allreads.push_back(read);

        previous_key = key;
        ++sequence_id;
    };

    while (std::getline(in, line)) {
        if (!line.empty() && line[0] == format) {
            parse_record();
            buffer = {line};
        } else {
            buffer.push_back(line);
        }
    }
    parse_record();

    const auto elapsed = std::chrono::duration_cast<std::chrono::seconds>(
        std::chrono::steady_clock::now() - started).count();
    if(verbose){
        std::cout << "Finished parsing in " << elapsed << "s. "
                  << sequence_id << " read entries to deconvolve, "
                  << skipped_reads << " records skipped.\n";
    }
}

void compute_batch_minimizers(int k, int h, int w, vector<Read>& allreads,
                              const vector<long long int>& batch, int worker_id,
                              int num_workers)
{
    // Each read belongs to one compute worker, which can initialize every shard.
    for (std::size_t i = worker_id; i < batch.size(); i += num_workers) {
        allreads[batch[i]].compute_minimisers(k, h, w, num_workers);
    }
}

// Original whole-dataset index_kmers(), retained for reference.
/*
// Build one index shard. All workers visit the same clouds, but each
// worker processes only the minimizers assigned to its shard.
void index_kmers(int k, vector<vector<BarcodeId>>& kmers, vector<Read>& allreads,
                 int thread_id, const vector<vector<long long int>>& readClouds,
                 bool verbose)
{
    const auto started = high_resolution_clock::now();
    const auto progress_interval = allreads.size() / 100 + 1;
    std::size_t indexed_reads = 0;
    nanoseconds lookup_time{0};

    unordered_map<Sequence, long int, Sequence::HashFunction> index;
    vector<Sequence> minis;

    // Cloud positions are barcode IDs, so every posting list is built in
    // ascending barcode order. A duplicate can only match its last entry.
    for (const auto& cloud : readClouds) {
        for (const auto read_id : cloud) {
            Read& read = allreads[read_id];
            minis.clear();
            read.get_minis_seq(k, minis, thread_id);

            for (const auto& mini : minis) {
                const auto lookup_start = verbose ? high_resolution_clock::now()
                                                  : high_resolution_clock::time_point{};
                const auto found = index.find(mini);
                if (found == index.end()) {
                    const auto slot = static_cast<long int>(kmers.size());
                    index[mini] = slot;
                    kmers.push_back({read.barcode});
                    read.new_mini(slot, thread_id);
                } else {
                    const auto slot = found->second;
                    // Every occurrence still contributes its read-level reference.
                    read.new_mini(slot, thread_id);
                    auto& barcodes = kmers[slot];
                    if (barcodes.back() != read.barcode) {
                        barcodes.push_back(read.barcode);
                    }
                }
                if (verbose) {
                    lookup_time += duration_cast<nanoseconds>(
                        high_resolution_clock::now() - lookup_start);
                }
            }

            ++indexed_reads;
            if (verbose && indexed_reads % progress_interval == 0) {
                cout << "Thread " << thread_id << " indexed "
                     << 100.0 * indexed_reads / allreads.size() << "% of its sequences\n";
            }
        }
    }

    if (verbose) {
        double total_barcodes = 0;
        for (const auto& barcodes : kmers) {
            total_barcodes += barcodes.size();
        }
        const auto average = kmers.empty() ? 0.0 : total_barcodes / kmers.size();
        cout << "Average barcodes per indexed k-mer: " << average << '\n';
        cout << "Thread " << thread_id << " spent "
             << duration<double>(lookup_time).count() << "s updating its index out of "
             << duration<double>(high_resolution_clock::now() - started).count()
             << "s total\n";
    }
}

*/

void index_kmers_batch(int k, vector<vector<BarcodeId>>& kmers, KmerLookup& lookup,
                       vector<Read>& allreads, int shard_id,
                       const vector<long long int>& batch)
{
    vector<Sequence> minis;
    for (const auto read_id : batch) {
        Read& read = allreads[read_id];
        minis.clear();
        read.get_minis_seq(k, minis, shard_id);

        for (const auto& mini : minis) {
            const auto found = lookup.find(mini);
            if (found == lookup.end()) {
                const auto slot = static_cast<long int>(kmers.size());
                lookup[mini] = slot;
                kmers.push_back({read.barcode});
                read.new_mini(slot, shard_id);
            } else {
                const auto slot = found->second;
                // Keep each read's minimizer reference, even for an existing barcode.
                read.new_mini(slot, shard_id);
                auto& barcodes = kmers[slot];
                // Barcode order spans batches, so checking the last ID is enough.
                if (barcodes.back() != read.barcode) {
                    barcodes.push_back(read.barcode);
                }
            }
        }
    }
}

// Filter frequent k-mers in place. Reads hold slot numbers, so clear
// discarded posting lists while retaining their slots.
void convert_kmers(vector<vector<BarcodeId>>& kmers, bool metagenomic, bool verbose)
{
    if (metagenomic) {
        return;
    }

    // Estimate the per-shard cutoff from k-mers with more than five barcodes.
    // Sum the integer counts before converting to float so slot order does
    // not affect rounding when accumulating counts for large datasets.
    unsigned long long coverage = 0;
    std::size_t count = 0;
    for (const auto& barcodes : kmers) {
        if (barcodes.size() > 5) {
            coverage += barcodes.size();
            ++count;
        }
    }
    if (count == 0) {
        return;
    }

    const float cutoff = 2.0f * (static_cast<float>(coverage) / count);
    std::size_t discarded = 0;
    for (auto& barcodes : kmers) {
        if (barcodes.size() > cutoff) {
            vector<BarcodeId>().swap(barcodes);
            ++discarded;
        }
    }
    if (verbose) {
        cout << "Discarded " << discarded << " of " << kmers.size()
             << " k-mers with more than " << cutoff << " barcodes\n";
    }
}

#include "measure_speed.h"

#include <algorithm>
#include <functional>

using std::cout;
using std::endl;
using std::vector;
using std::string;
using robin_hood::unordered_map;
using std::thread;
using std::ref; //to pass references in threads
using namespace std::chrono;
//using std::atomic; //to use atomic types (multithreading)


//main function of QD: organizes all steps the deconvolution
float measure_graph_building_time(int k, int h, int w, int num_threads, int dropout, bool metagenomic, string readsFile, string folderOut, string fileOut, bool verbose,
                                std::size_t reads_per_batch){

    double timeGraph = 0;
    auto t0 = high_resolution_clock::now();

    vector<vector<vector<BarcodeId>>> kmers (num_threads); //different index for each thread. kemrs[t][i] contains a list of barcodes containing the kmer indexed i on thread t
    vector <vector<long long int>> readClouds;
    vector <Read> allreads;

    unordered_map <string, long int> tagIDs;

    //first parse all the reads from the file
    int min_length = w+k; //then minimum length of a read to have it deconvolved
    parse_reads(readsFile, readClouds, allreads, tagIDs, min_length, verbose);


    const auto parsing_finished = high_resolution_clock::now();
    auto minimizer_time = high_resolution_clock::duration::zero();
    auto indexing_time = high_resolution_clock::duration::zero();
    {
        // Bound temporary minimizer storage by read entries (single reads or pairs).
        vector<long long int> batch;
        batch.reserve(std::min(reads_per_batch, allreads.size()));
        vector<thread> workers;
        workers.reserve(num_threads - 1);
        // One lookup per shard survives all batches. Existing slots stay stable.
        vector<KmerLookup> lookups(num_threads);

        const auto process_batch = [&]() {
            const auto started = high_resolution_clock::now();
            for (int i = 1; i < num_threads; ++i) {
                workers.emplace_back(compute_batch_minimizers, k, h, w, ref(allreads),
                                     std::cref(batch), i, num_threads);
            }
            compute_batch_minimizers(k, h, w, allreads, batch, 0, num_threads);
            for (auto& worker : workers) {
                worker.join();
            }
            workers.clear();
            const auto minimizers_ready = high_resolution_clock::now();
            minimizer_time += minimizers_ready - started;

            // After the join, each worker may read the batch and update its own shard.
            for (int i = 1; i < num_threads; ++i) {
                workers.emplace_back(index_kmers_batch, k, ref(kmers[i]), ref(lookups[i]),
                                     ref(allreads), i, std::cref(batch));
            }
            index_kmers_batch(k, kmers[0], lookups[0], allreads, 0, batch);
            for (auto& worker : workers) {
                worker.join();
            }
            workers.clear();

            // Every shard has consumed these sequences. Clustering uses only the IDs.
            for (const auto read_id : batch) {
                allreads[read_id].release_indexing_storage();
            }
            indexing_time += high_resolution_clock::now() - minimizers_ready;
            batch.clear();
        };

        // Allow a cloud to span batches without interleaving another cloud.
        for (const auto& cloud : readClouds) {
            for (const auto read_id : cloud) {
                batch.push_back(read_id);
                if (batch.size() == reads_per_batch) {
                    process_batch();
                }
            }
        }
        if (!batch.empty()) {
            process_batch();
        }
    } // Release the lookup tables before filtering or allocating graphs.

    const auto t1_5 = high_resolution_clock::now();
    if (verbose) {
        cout << "In total, indexing reads took me "
             << duration_cast<seconds>(t1_5 - t0).count() << "s, among which "
             << duration_cast<seconds>(parsing_finished - t0).count() << "s for parsing, "
             << duration_cast<seconds>(minimizer_time).count() << "s for finding minimizers and "
             << duration_cast<seconds>(indexing_time).count() << "s for building the index\n";
    }

    // The index already contains unique barcode IDs. Filter each shard in place.
    vector<thread> threadsConvert;
    for (int t = 1; t < num_threads; ++t) {
        threadsConvert.emplace_back(convert_kmers, ref(kmers[t]), metagenomic, verbose);
    }
    convert_kmers(kmers[0], metagenomic, verbose);
    for (auto& worker : threadsConvert) {
        worker.join();
    }

    auto t10 = high_resolution_clock::now();

    vector<thread> threads;

    for (int i = 1 ; i < num_threads ; i++){

        threads.push_back(thread(thread_deconvolve, 3, ref(tagIDs), ref(readClouds), ref(allreads), ref(kmers), i, num_threads, dropout, folderOut, metagenomic, verbose));

    }
    thread_deconvolve(3, ref(tagIDs), ref(readClouds), ref(allreads), ref(kmers), 0, num_threads, dropout, folderOut, metagenomic, verbose);

    //now join all the threads
    for (vector<thread>::iterator it = threads.begin() ; it != threads.end() ; ++it)
    {
        it->join();
    }

	auto t2 = high_resolution_clock::now();

    //now write the output
    if(verbose){
        cout << "Finished deconvolving, now writing to the output" << endl;
    }
    fasta_output(readsFile, fileOut, allreads, min_length);

    auto t3 = high_resolution_clock::now();

    if(verbose){
        cout << "Indexation time : " << duration_cast<seconds>(t1_5 - t0).count() << "s, conversion time "<< duration_cast<seconds>(t10 - t1_5).count() <<"s, alignment time " << duration_cast<milliseconds>(t2 - t10).count()/1000 << "s, output time " << duration_cast<milliseconds>(t3 - t2).count()/1000 << "s" << endl;
    }
	return duration_cast<seconds>(t2 - t0).count();

}

void systematic_times(int k, int w){

    string exp1 = "eval/reads_1Mb_cov25_redundance4_1.fasta";
    string exp2 = "eval/reads_1Mb_cov50_redundance4_1.fasta";
    string exp3 = "eval/reads_1Mb_cov50_redundance15_1.fasta";

    string exp4 = "eval/reads_10Mb_cov25_redundance4_1.fasta";
    string exp5 = "eval/reads_10Mb_cov50_redundance4_1.fasta";
    string exp6 = "eval/reads_10Mb_cov50_redundance15_1.fasta";

    string exp7 = "eval/reads_100Mb_cov25_redundance4_1.fasta";
    string exp8 = "eval/reads_100Mb_cov50_redundance4_1.fasta";
    string exp9 = "eval/reads_100Mb_cov50_redundance15_1.fasta";

    string exp10 = "eval/reads_1Gb_cov25_redundance4_1.fasta";
    string exp11 = "eval/reads_1Gb_cov50_redundance4_1.fasta";
    string exp12 = "eval/reads_1Gb_cov50_redundance15_1.fasta";

//	cout << exp1 << "\t" << measure_graph_building_time(k, w, exp1) << "s" << endl;
//	cout << exp2 << "\t" << measure_graph_building_time(k, w, exp2) << "s" << endl;
//	cout << exp3 << "\t" << measure_graph_building_time(k, w, exp3) << "s" << endl;

//	cout << exp4 << "\t" << measure_graph_building_time(k, w, exp4) << "s" << endl;
//	cout << exp5 << "\t" << measure_graph_building_time(k, w, exp5) << "s" << endl;
//	cout << exp6 << "\t" << measure_graph_building_time(k, w, exp6) << "s" << endl;

//	cout << exp7 << "\t" << measure_graph_building_time(k, exp1) << "s" << endl;
//	cout << exp8 << "\t" << measure_graph_building_time(k, exp1) << "s" << endl;
//	cout << exp9 << "\t" << measure_graph_building_time(k, exp1) << "s" << endl;
//
//	cout << exp10 << "\t" << measure_graph_building_time(k, exp1) << "s" << endl;
//	cout << exp11 << "\t" << measure_graph_building_time(k, exp1) << "s" << endl;
//	cout << exp12 << "\t" << measure_graph_building_time(k, exp1) << "s" << endl;
}

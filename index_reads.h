#ifndef INDEX_READS_INCLUDED
#define INDEX_READS_INCLUDED

#include "tools.h"
#include "read.h"

#include <string>
#include <fstream>
#include <vector>
#include <unordered_map>
#include <iostream>
#include <list>
#include <set>

void parse_reads(std::string fileReads, std::vector<std::vector<long long int>> &readClouds, std::vector <Read> &allreads, robin_hood::unordered_map <std::string, long int> &tagIDs, int min_length, bool verbose); //function to compile all reads before dispatching the work among the several threads

using KmerLookup = robin_hood::unordered_map<Sequence, long int, Sequence::HashFunction>;

void compute_batch_minimizers(int k, int h, int w, std::vector<Read>& allreads,
                              const std::vector<long long int>& batch, int worker_id,
                              int num_workers);

void index_kmers_batch(int k, std::vector<std::vector<BarcodeId>>& kmers,
                       KmerLookup& lookup, std::vector<Read>& allreads, int shard_id,
                       const std::vector<long long int>& batch);

void convert_kmers(std::vector<std::vector<BarcodeId>>& kmers, bool metagenomic, bool verbose);
#endif //INDEX_READS_INCLUDED

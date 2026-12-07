#ifndef READ_H
#define READ_H

#include <cstdint>
#include <vector>
#include <thread>
#include <mutex>

#include "tools.h"

using BarcodeId = std::uint32_t;

class Read
{

public:
    BarcodeId barcode = 0;
    short barcode_extension = 0; //here a number to deconvolve the reads
    Sequence sequence;
    Sequence sequence_paired; //if the read is paired, here is the other end

    void new_mini(long int idx, int thread_id);
    std::vector<std::vector<long int>> &get_minis();
    void get_minis_seq(int k, std::vector<Sequence> &res, int thread_id);
    std::vector<std::vector<int>> get_pos_minis();

    // Allocate shard buffers only when this read enters the indexing batch.
    void compute_minimisers(int k, int h, int w, int num_shards);

    // Call after all indexing workers for this batch have joined. Retains minimizer IDs for clustering.
    void release_indexing_storage();

private :

    // each long int represents the index of the minimizer in the index
    std::vector<std::vector<long int>> minis; //one vector for each thread (in the simplest case, juste a vector)

    //each int is the position of a minimizer on the sequence
    std::vector<std::vector<int>> minis_seq;
    std::vector<std::vector<int>> minis_seq_rev;

    std::vector<std::vector<int>> minis_paired_seq;
    std::vector<std::vector<int>> minis_paired_seq_rev;

};

#endif // READ_H

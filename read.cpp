#include "read.h"

using std::vector;

Read::Read(int num_threads)
{
    for (int t = 0 ; t < num_threads ; t++){
        minis.push_back({});
    }
    for (int t = 0 ; t < num_threads ; t++){
        minis_seq.push_back({});
        minis_paired_seq.push_back({});
    }
    for (int t = 0 ; t < num_threads ; t++){
        minis_seq_rev.push_back({});
        minis_paired_seq_rev.push_back({});
    }
    barcode_extension = 0;
}

void Read::new_mini(long idx, int thread_id){

    // //lock the mutex : only one thread can appen to minis at the same time
    //mutex.lock();

    minis[thread_id].push_back(idx);

    //mutex.unlock();
}

std::vector<std::vector<long int>>& Read::get_minis(){
    return minis;
}

void Read::get_minis_seq(int k, std::vector<Sequence>& res, int thread_id)
{
    const auto append_and_release = [&](Sequence& bases, vector<int>& positions) {
        for (int pos : positions) {
            res.push_back(bases.subseq(pos, k));
        }
        // Each worker owns these position buffers. Free their capacity
        // once the positions have been materialized as k-mers.
        vector<int>().swap(positions);
    };

    append_and_release(sequence, minis_seq[thread_id]);

    auto& reverse_positions = minis_seq_rev[thread_id];
    if (!reverse_positions.empty()) {
        auto reverse = sequence.reverse_complement();
        append_and_release(reverse, reverse_positions);
    }

    if (sequence_paired.size() > 0) {
        append_and_release(sequence_paired, minis_paired_seq[thread_id]);

        auto& paired_reverse_positions = minis_paired_seq_rev[thread_id];
        if (!paired_reverse_positions.empty()) {
            auto reverse = sequence_paired.reverse_complement();
            append_and_release(reverse, paired_reverse_positions);
        }
    }
}

//essentially a function to debug
std::vector<std::vector<int>> Read::get_pos_minis(){
    return minis_seq;
}

void Read::release_indexing_storage()
{
    sequence = Sequence{};
    sequence_paired = Sequence{};
    vector<vector<int>>().swap(minis_seq);
    vector<vector<int>>().swap(minis_seq_rev);
    vector<vector<int>>().swap(minis_paired_seq);
    vector<vector<int>>().swap(minis_paired_seq_rev);
}

void Read::compute_minimisers(int k, int h, int w){

    sequence.minimisers(h,k,w, minis_seq);
    sequence.reverse_complement().minimisers(h,k,w,minis_seq_rev); //append to minis_seq also the minimisers of the reverse complement

    //do not forget the paired read
    if (sequence_paired.size() > 0){
        sequence_paired.minimisers(h, k, w, minis_paired_seq);
        sequence_paired.reverse_complement().minimisers(h,k,w, minis_paired_seq_rev);
    }
}

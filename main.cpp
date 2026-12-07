#include <stdio.h>
#include <cstddef>
#include <limits>
#include "measure_speed.h"
#include "tests.h"
#include "cluster_graph.h"
#include "clipp.h" //library to build command line interfaces

using std::cout;
using std::endl;
using std::string;
using robin_hood::unordered_map;
using namespace clipp;

static std::size_t parse_batch_size(const string& text)
{
    std::size_t size = 0;
    const auto max_size = std::numeric_limits<std::size_t>::max();
    for (const char character : text) {
        if (character < '0' || character > '9') {
            return 0;
        }
        const auto digit = static_cast<std::size_t>(character - '0');
        if (size > (max_size - digit) / 10) {
            return 0;
        }
        size = size * 10 + digit;
    }
    return size;
}

int main(int argc, char *argv[])
{

    //create_exps();
    //rapid_check();

    //int num_threads = 2;
    //measure_graph_building_time(20,3,40, num_threads,"/home/zaltabar/Documents/Ecole/X/4A/stage_M2/code/eval/reads_1Mb_cov25_redundance4.fastq", "/home/zaltabar/Documents/Ecole/X/4A/stage_M2/code/evalGraphs/",  "/home/zaltabar/Documents/Ecole/X/4A/stage_M2/code/evalGraphs/output.tsv" );
    //measure_graph_building_time(20,3,40, num_threads,"/home/zaltabar/Documents/Ecole/X/4A/stage_M2/datasets/H_numata/barcoded.tiny.fastq", "/home/zaltabar/Documents/Ecole/X/4A/stage_M2/code/evalGraphs/", "/home/zaltabar/Documents/Ecole/X/4A/stage_M2/code/evalGraphs/output.tsv" );
    //measure_graph_building_time(20,3,40, num_threads,"/home/zaltabar/Documents/Ecole/X/4A/stage_M2/datasets/mock_metagenomes/10M.data1_atgctgaaq.small.fq", "/home/zaltabar/Documents/Ecole/X/4A/stage_M2/code/evalGraphs/", "/home/zaltabar/Documents/Ecole/X/4A/stage_M2/code/evalGraphs/output.tsv" );

    int k = 21 , w = 40 , h = 3, t = 1, a=0;
    bool metagenomic = false;
    bool verbose = false;
    string infile, outfolder, outfile;
    string batch_size_arg = "8192";
    auto cli = (
            required("-i", "--input-file").doc("input file (mandatory)") & opt_value("in.fq", infile),
            required("-o", "--output-file").doc("file to write the output (mandatory)") & opt_value("out.fq", outfile),
            option("-b", "--batch-size").doc("Read entries per minimizer batch [default: " + batch_size_arg + "]") & value("8192", batch_size_arg),
            option("-d", "--density").doc("on average 1/2^d kmers are sparse kmers [default:3]") & opt_value("3", h),
            option("-a", "--dropout").doc("QD does not try to deconvolve clouds smaller than this value [default:0]") & opt_value("0", a),
            option("-k", "--kmers-length").doc("size of kmers [default:20]") & opt_value("20", k),
            option("-m", "--metagenome").set(metagenomic).doc("Use this option on metagenomic samples"),
            option("-t", "--threads").doc("number of threads [default:1]") & opt_value("1", t),
            option("-w", "--window-size").doc("size of window guaranteed to contain at least one minimizing kmer [default:40]") & opt_value("40", w),
            option("-v", "--verbose").set(verbose).doc("Log run information to stderr")

        );

    if(!parse(argc, argv, cli)) {
        cout << "Could not parse the arguments" << endl;
        cout << make_man_page(cli, argv[0]);
        return 1;
    }
    else {
        const auto reads_per_batch = parse_batch_size(batch_size_arg);
        if (reads_per_batch == 0) {
            std::cerr << "--batch-size must be a positive integer within range.\n";
            return 1;
        }

        //now deduce the output folder from the output file
        bool write = false;
        for (int i = 1 ; i <= outfile.size() ; i++){
            if (outfile[outfile.size()-i] == '/'){
                write = true;
            }
            if (write){
                outfolder = outfile[outfile.size()-i] + outfolder;
            }
        }

        if(verbose) {
            cout << "Launching deconvolution, with arguments : k=" <<k << " d=" << h << " w=" << w << " t=" << t << " batch-size=" << reads_per_batch << " infile=" << infile << " outfile=" << outfile << endl;
        }
        measure_graph_building_time(k, h, w, t, a, metagenomic, infile, outfolder, outfile,
                                    verbose, reads_per_batch);
    }

    return 0;
}

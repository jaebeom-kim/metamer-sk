// metamer-sk: C++ implementation of metamer FracMinHash sketching.
// Commands: sketch (CDS fasta -> .msk), compare (two .msk -> stats TSV),
// profile (reads vs a directory of .msk -> detections with calibrated ANI,
// conformal CIs, and abundance). See usage() / README.md.
#include <cstdio>
#include <cstring>
#include <dirent.h>
#include <exception>
#include <string>
#include <vector>
#include "profile.hpp"
#include "sketch.hpp"

static int usage() {
    std::fprintf(stderr,
        "metamer-sk — metamer FracMinHash sketching (M15-9 configuration)\n"
        "usage:\n"
        "  metamer-sk sketch -i <cds.fna> -o <out.msk> [-c <scaled=200>] [-k <9>] [-t <threads=1>] [--multi]\n"
        "                           --multi stores every distinct backing per sampled key\n"
        "  metamer-sk compare <a.msk> <b.msk> [-t <threads=1>]\n"
        "  metamer-sk index <sketch_dir> -o <db.mskdb> [-t <threads=1>]   (+ sanity report)\n"
        "  metamer-sk profile -d <sketch_dir|db.mskdb> -r <reads.fa/fq[.gz]>\n"
        "     [--assign wta|em|backing|bem]\n"
        "                           key assignment: winner-take-all (default),\n"
        "                           EM per key, hard per-backing routing, or\n"
        "                           bem = EM per backing (recommended)\n"
        "     [--genus-map <tsv>]   genome<TAB>genus map; enables genus-level\n"
        "                           aggregated detections (level column)\n"
        "     [--min-assigned N] [--min-ani A] [--min-afrac F]\n"
        "     [--no-err-correction]\n");
    return 1;
}

static int run_cli(int argc, char** argv);

int main(int argc, char** argv) {
#ifdef _OPENMP
    omp_set_dynamic(0);  // honor each command's explicit -t count
#endif
    try {
        return run_cli(argc, argv);
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 2;
    }
}

static int run_cli(int argc, char** argv) {
    if (argc < 2) return usage();
    const std::string cmd = argv[1];

    if (cmd == "sketch") {
        std::string in, out;
        uint64_t scaled = 200;
        int k = 9;
        int threads = 1;
        bool multi = false;
        for (int i = 2; i < argc;) {
            if (!std::strcmp(argv[i], "--multi")) { multi = true; ++i; continue; }
            if (i + 1 >= argc) return usage();
            if (!std::strcmp(argv[i], "-i")) in = argv[i + 1];
            else if (!std::strcmp(argv[i], "-o")) out = argv[i + 1];
            else if (!std::strcmp(argv[i], "-c")) scaled = std::strtoull(argv[i + 1], nullptr, 10);
            else if (!std::strcmp(argv[i], "-k")) k = std::atoi(argv[i + 1]);
            else if (!std::strcmp(argv[i], "-t")) threads = std::max(1, std::atoi(argv[i + 1]));
            else return usage();
            i += 2;
        }
        if (in.empty() || out.empty() || k < 2 || k > 10) return usage();
        msk::Sketch s = msk::sketch_cds(in, k, scaled, multi, threads);
        s.save(out);
        std::fprintf(stderr, "sketched %zu keys (k=%d, c=%llu) -> %s\n",
                     s.keys.size(), k, (unsigned long long)scaled, out.c_str());
        return 0;
    }

    if (cmd == "index") {
        // metamer-sk index <sketch_dir> -o db.mskdb  (+ sanity report)
        std::string dir, out;
        int threads = 1;
        for (int i = 2; i < argc; ++i) {
            if (!std::strcmp(argv[i], "-o") && i + 1 < argc) out = argv[++i];
            else if (!std::strcmp(argv[i], "-t") && i + 1 < argc)
                threads = std::max(1, std::atoi(argv[++i]));
            else if (argv[i][0] != '-') dir = argv[i];
            else return usage();
        }
        if (dir.empty() || out.empty()) return usage();
        msk::Profiler prof;
        DIR* dp = opendir(dir.c_str());
        if (!dp) { std::fprintf(stderr, "cannot open %s\n", dir.c_str()); return 1; }
        std::vector<std::string> files;
        while (dirent* e = readdir(dp)) {
            std::string fn = e->d_name;
            if (fn.size() > 4 && fn.substr(fn.size() - 4) == ".msk")
                files.push_back(fn);
        }
        closedir(dp);
        std::sort(files.begin(), files.end());
        // sanity: sketch-size/CDS-length ratio outliers + duplicate key sets
        std::vector<double> dens;
        std::unordered_map<uint64_t, std::string> keyhash;
        int warn = 0;
        auto consume = [&](const std::string& fn, msk::Sketch&& s) {
            std::string name = fn.substr(0, fn.size() - 4);
            if (s.total_nt > 0)
                dens.push_back(1e6 * s.keys.size() / s.total_nt);
            uint64_t h = 1469598103934665603ULL;
            for (uint64_t k : s.keys) h = (h ^ k) * 1099511628211ULL;
            auto it = keyhash.find(h);
            if (it != keyhash.end()) {
                std::fprintf(stderr, "WARN duplicate sketch: %s == %s\n",
                             name.c_str(), it->second.c_str());
                ++warn;
            } else keyhash.emplace(h, name);
            prof.add_genome(name, s);
        };
        // Load a small batch concurrently, then consume it in filename order.
        // This keeps DB construction deterministic without holding every
        // sketch in memory at once.
        for (size_t start = 0; start < files.size(); start += static_cast<size_t>(threads)) {
            const size_t count = std::min(static_cast<size_t>(threads), files.size() - start);
            std::vector<msk::Sketch> batch(count);
            std::vector<std::exception_ptr> errors(count);
#pragma omp parallel for schedule(static) num_threads(static_cast<int>(count)) if(count > 1)
            for (size_t j = 0; j < count; ++j) {
                try {
                    batch[j] = msk::Sketch::load(dir + "/" + files[start + j]);
                } catch (...) {
                    errors[j] = std::current_exception();
                }
            }
            for (size_t j = 0; j < count; ++j) {
                if (errors[j]) std::rethrow_exception(errors[j]);
                consume(files[start + j], std::move(batch[j]));
            }
        }
        if (!dens.empty()) {
            std::vector<double> sorted = dens;
            std::sort(sorted.begin(), sorted.end());
            double med = sorted[sorted.size() / 2];
            size_t i = 0;
            for (const auto& fn : files) {
                if (i < dens.size() &&
                    (dens[i] < 0.5 * med || dens[i] > 2.0 * med)) {
                    std::fprintf(stderr,
                                 "WARN sketch density outlier: %s "
                                 "(%.1f keys/Mb vs median %.1f)\n",
                                 fn.c_str(), dens[i], med);
                    ++warn;
                }
                ++i;
            }
        }
        prof.finalize();
        prof.save_db(out);
        std::fprintf(stderr, "indexed %zu genomes -> %s (%d warnings)\n",
                     prof.names_.size(), out.c_str(), warn);
        return 0;
    }

    if (cmd == "profile") {
        std::string dir, reads, assign = "wta", genus_map;
        bool err_correct = true;
        int min_assigned = msk::DET_MIN_ASSIGNED;
        double min_naive = msk::DET_MIN_NAIVE;
        double min_afrac = msk::DET_MIN_AFRAC;
        int min_clearwins = 50;
        bool variants = true;
        int threads = 1;
        int frame_max_stops = -1;
        double err_rate = -1.0;
        for (int i = 2; i < argc; ++i) {
            if (!std::strcmp(argv[i], "-d") && i + 1 < argc) dir = argv[++i];
            else if (!std::strcmp(argv[i], "-r") && i + 1 < argc) reads = argv[++i];
            else if (!std::strcmp(argv[i], "--no-err-correction")) err_correct = false;
            else if (!std::strcmp(argv[i], "--min-assigned") && i + 1 < argc)
                min_assigned = std::atoi(argv[++i]);
            else if (!std::strcmp(argv[i], "--min-ani") && i + 1 < argc)
                min_naive = std::atof(argv[++i]);
            else if (!std::strcmp(argv[i], "--min-afrac") && i + 1 < argc)
                min_afrac = std::atof(argv[++i]);
            else if (!std::strcmp(argv[i], "--min-clearwins") && i + 1 < argc)
                min_clearwins = std::atoi(argv[++i]);
            else if (!std::strcmp(argv[i], "--no-variants")) variants = false;
            else if (!std::strcmp(argv[i], "-t") && i + 1 < argc)
                threads = std::atoi(argv[++i]);
            else if (!std::strcmp(argv[i], "--frame-filter") && i + 1 < argc)
                frame_max_stops = std::atoi(argv[++i]);
            else if (!std::strcmp(argv[i], "--err-rate") && i + 1 < argc)
                err_rate = std::atof(argv[++i]);
            else if (!std::strcmp(argv[i], "--assign") && i + 1 < argc)
                assign = argv[++i];
            else if (!std::strcmp(argv[i], "--genus-map") && i + 1 < argc)
                genus_map = argv[++i];
            else return usage();
        }
        if (dir.empty() || reads.empty()) return usage();
        msk::Profiler prof;
        if (assign == "wta") prof.assign_ = msk::Profiler::Assign::WTA;
        else if (assign == "em") prof.assign_ = msk::Profiler::Assign::EM;
        else if (assign == "backing") prof.assign_ = msk::Profiler::Assign::BACKING;
        else if (assign == "bem") prof.assign_ = msk::Profiler::Assign::BEM;
        else return usage();
        prof.err_correct_ = err_correct;
        prof.min_assigned_ = min_assigned;
        prof.min_naive_ = min_naive;
        prof.min_afrac_ = min_afrac;
        prof.min_clearwins_ = min_clearwins;
        prof.variants_ = variants;
        prof.threads_ = threads;
        prof.frame_max_stops_ = frame_max_stops;
        prof.err_rate_ = err_rate;
        DIR* dp = opendir(dir.c_str());
        if (dp) {
            std::vector<std::string> files;
            while (dirent* e = readdir(dp)) {
                std::string fn = e->d_name;
                if (fn.size() > 4 && fn.substr(fn.size() - 4) == ".msk")
                    files.push_back(fn);
            }
            closedir(dp);
            std::sort(files.begin(), files.end());
            for (const auto& fn : files)
                prof.add_genome(fn.substr(0, fn.size() - 4),
                                msk::Sketch::load(dir + "/" + fn));
        } else {
            prof.load_db(dir);  // single-file container (metamer-sk index)
        }
        prof.finalize();
        if (!genus_map.empty()) prof.load_genus_map(genus_map);
        std::fprintf(stderr, "DB: %zu genomes, %zu entries, %zu distinct keys\n",
                     prof.names_.size(), prof.ekey_.size(), prof.ukey_.size());
        auto results = prof.run(reads);
        if (frame_max_stops >= 0)
            std::fprintf(stderr, "frame filter: scanned %ld, skipped %ld "
                         "(%.1f%%)\n", prof.frames_scanned_,
                         prof.frames_skipped_,
                         100.0 * prof.frames_skipped_ /
                             std::max(prof.frames_scanned_ +
                                      prof.frames_skipped_, 1L));
        std::fprintf(stderr, "error-contamination delta (per-site): %.6f%s\n",
                     prof.delta_estimated_,
                     err_correct ? "" : " (correction disabled)");
        std::printf("genome\tlevel\tsketch\tmatched\tassigned\tclearwins\tcont\t"
                    "lambda\tcorr_cont\tmatch_div\tmatch_div_raw\terr_delta\t"
                    "naive_ani\tcal_ani\test_ani\test_corr\tci90_lo\tci90_hi\t"
                    "seq_abundance_pct\n");
        for (const auto& r : results)
            std::printf("%s\t%s\t%zu\t%d\t%d\t%d\t%.5f\t%.4f\t%.5f\t%.6f\t"
                        "%.6f\t%.6f\t%.3f\t%.3f\t%.3f\t%.3f\t%.2f\t%.2f\t%.4f\n",
                        r.name.c_str(), r.level.c_str(), r.sketch, r.matched,
                        r.assigned, r.clearwins, r.cont, r.lambda, r.corr_cont,
                        r.div, r.div_raw, r.delta, r.naive, r.cal, r.est,
                        r.est_corr, r.ci_lo, r.ci_hi, r.abundance);
        return 0;
    }

    if (cmd == "compare") {
        if (argc != 4 && argc != 6) return usage();
        int threads = 1;
        if (argc == 6) {
            if (std::strcmp(argv[4], "-t")) return usage();
            threads = std::max(1, std::atoi(argv[5]));
        }
        msk::Sketch a = msk::Sketch::load(argv[2]);
        msk::Sketch b = msk::Sketch::load(argv[3]);
        msk::CompareResult r = msk::compare(a, b, threads);
        std::printf("n1\tn2\tshared\tcontainment\tmean_ham\tpersite_div\t"
                    "pos1_frac\tpos2_frac\tpos3_frac\n");
        std::printf("%zu\t%zu\t%zu\t%.6f\t%.6f\t%.8f\t%.6f\t%.6f\t%.6f\n",
                    r.n1, r.n2, r.shared, r.containment, r.mean_ham,
                    r.persite_div, r.pos_frac[0], r.pos_frac[1], r.pos_frac[2]);
        return 0;
    }

    return usage();
}

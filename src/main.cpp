// metamer-sk: C++ implementation of metamer FracMinHash sketching.
// Commands:
//   sketch  -i <cds.fna> -o <out.msk> [-c scaled=200] [-k 9]
//   compare <a.msk> <b.msk>              (TSV row to stdout)
#include <cstdio>
#include <cstring>
#include <string>
#include "sketch.hpp"

static int usage() {
    std::fprintf(stderr,
        "metamer-sk — metamer FracMinHash sketching (M15-9 configuration)\n"
        "usage:\n"
        "  metamer-sk sketch -i <cds.fna> -o <out.msk> [-c <scaled=200>] [-k <9>]\n"
        "  metamer-sk compare <a.msk> <b.msk>\n");
    return 1;
}

int main(int argc, char** argv) {
    if (argc < 2) return usage();
    const std::string cmd = argv[1];

    if (cmd == "sketch") {
        std::string in, out;
        uint64_t scaled = 200;
        int k = 9;
        for (int i = 2; i + 1 < argc; i += 2) {
            if (!std::strcmp(argv[i], "-i")) in = argv[i + 1];
            else if (!std::strcmp(argv[i], "-o")) out = argv[i + 1];
            else if (!std::strcmp(argv[i], "-c")) scaled = std::strtoull(argv[i + 1], nullptr, 10);
            else if (!std::strcmp(argv[i], "-k")) k = std::atoi(argv[i + 1]);
            else return usage();
        }
        if (in.empty() || out.empty() || k < 2 || k > 10) return usage();
        msk::Sketch s = msk::sketch_cds(in, k, scaled);
        s.save(out);
        std::fprintf(stderr, "sketched %zu keys (k=%d, c=%llu) -> %s\n",
                     s.keys.size(), k, (unsigned long long)scaled, out.c_str());
        return 0;
    }

    if (cmd == "compare") {
        if (argc != 4) return usage();
        msk::Sketch a = msk::Sketch::load(argv[2]);
        msk::Sketch b = msk::Sketch::load(argv[3]);
        msk::CompareResult r = msk::compare(a, b);
        std::printf("n1\tn2\tshared\tcontainment\tmean_ham\tpersite_div\t"
                    "pos1_frac\tpos2_frac\tpos3_frac\n");
        std::printf("%zu\t%zu\t%zu\t%.6f\t%.6f\t%.8f\t%.6f\t%.6f\t%.6f\n",
                    r.n1, r.n2, r.shared, r.containment, r.mean_ham,
                    r.persite_div, r.pos_frac[0], r.pos_frac[1], r.pos_frac[2]);
        return 0;
    }

    return usage();
}

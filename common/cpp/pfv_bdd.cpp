// pfv_bdd.cpp -- BDD-based formal verification of an adder given as AIG (ASCII AIGER).
//
//   pfv_bdd --dut dut.aag --ref ref.aag --n N [--arch NAME] [--csv results.csv] [--no-track]
//
//   1. parse both .aag files (Yosys `write_aiger -ascii -symbols`)
//   2. symbolic simulation of the DUT with CUDD (fixed order a0 b0 a1 b1 ... , LSB on top,
//      dynamic reordering OFF)  ->  one ROBDD per sum bit
//   3. same for the reference ripple-carry adder
//   4. ROBDDs are canonical  =>  equivalent iff the root pointers are identical
//
// Reported: run-time of each phase, peak live nodes (CUDD) and the largest single BDD
// created while simulating the DUT (CUDD DAG size, complement edges).
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
extern "C" {
#include "cudd.h"
}

using Clock = std::chrono::steady_clock;
static double secs(Clock::time_point a, Clock::time_point b) { return std::chrono::duration<double>(b - a).count(); }

struct Aig {
    unsigned M = 0, I = 0, L = 0, O = 0, A = 0;
    std::vector<unsigned> in_lit, out_lit;
    struct And { unsigned lhs, r0, r1; };
    std::vector<And> ands;
    std::vector<std::string> in_name, out_name;   // "a[3]" ...
};

static Aig parse_aag(const std::string &path) {
    std::ifstream f(path);
    if (!f) { std::cerr << "cannot open " << path << "\n"; exit(2); }
    Aig g; std::string tag;
    f >> tag >> g.M >> g.I >> g.L >> g.O >> g.A;
    if (tag != "aag") { std::cerr << path << ": not an ASCII AIGER file\n"; exit(2); }
    if (g.L) { std::cerr << "sequential AIGs are not supported\n"; exit(2); }
    g.in_lit.resize(g.I); g.out_lit.resize(g.O); g.ands.resize(g.A);
    g.in_name.assign(g.I, ""); g.out_name.assign(g.O, "");
    for (auto &x : g.in_lit) f >> x;
    for (auto &x : g.out_lit) f >> x;
    for (auto &a : g.ands) f >> a.lhs >> a.r0 >> a.r1;
    std::string line; std::getline(f, line);
    while (std::getline(f, line)) {                 // symbol table: "i0 a[0]" / "o3 s[3]"
        if (line.empty()) continue;
        if (line[0] == 'c') break;
        if (line[0] != 'i' && line[0] != 'o') continue;
        std::istringstream ss(line);
        std::string key, name; ss >> key >> name;
        size_t idx = std::stoul(key.substr(1));
        if (key[0] == 'i' && idx < g.I) g.in_name[idx] = name;
        if (key[0] == 'o' && idx < g.O) g.out_name[idx] = name;
    }
    return g;
}

// "a[12]" -> BDD variable index (a_i -> 2i, b_i -> 2i+1): interleaved, LSB first.
static int var_index(const std::string &nm, unsigned n) {
    size_t lb = nm.find('['), rb = nm.find(']');
    if (lb == std::string::npos || rb == std::string::npos) { std::cerr << "bad input name '" << nm << "'\n"; exit(2); }
    unsigned bit = std::stoul(nm.substr(lb + 1, rb - lb - 1));
    char c = nm[0];
    if (bit >= n || (c != 'a' && c != 'b')) { std::cerr << "unexpected input '" << nm << "'\n"; exit(2); }
    return 2 * bit + (c == 'b');
}

struct SimStats { double time = 0; size_t max_bdd = 0; size_t and_calls = 0; };

// Symbolic simulation.  Intermediate BDDs are released as soon as their last fan-out is used.
static std::vector<DdNode *> simulate(DdManager *m, const Aig &g, unsigned n, bool track, SimStats &st) {
    auto t0 = Clock::now();
    std::vector<DdNode *> val(g.M + 1, nullptr);
    std::vector<int> uses(g.M + 1, 0);
    val[0] = Cudd_ReadLogicZero(m);
    for (unsigned i = 0; i < g.I; i++)
        val[g.in_lit[i] >> 1] = Cudd_bddIthVar(m, var_index(g.in_name[i], n));
    for (auto &a : g.ands) { uses[a.r0 >> 1]++; uses[a.r1 >> 1]++; }
    for (auto o : g.out_lit) uses[o >> 1]++;
    auto lit = [&](unsigned l) -> DdNode * {
        DdNode *x = val[l >> 1];
        if (!x) { std::cerr << "AIG is not topologically ordered (lit " << l << ")\n"; exit(2); }
        return (l & 1) ? Cudd_Not(x) : x;
    };
    std::vector<bool> is_input(g.M + 1, false);
    for (auto l : g.in_lit) is_input[l >> 1] = true;
    for (auto &a : g.ands) {                         // AIGER guarantees rhs < lhs
        DdNode *r = Cudd_bddAnd(m, lit(a.r0), lit(a.r1));
        Cudd_Ref(r);
        val[a.lhs >> 1] = r;
        st.and_calls++;
        if (track) { size_t s = Cudd_DagSize(r); if (s > st.max_bdd) st.max_bdd = s; }
        for (unsigned v : {a.r0 >> 1, a.r1 >> 1})
            if (--uses[v] == 0 && v != 0 && !is_input[v]) { Cudd_RecursiveDeref(m, val[v]); val[v] = nullptr; }
    }
    std::vector<DdNode *> outs;
    for (auto o : g.out_lit) { DdNode *x = lit(o); Cudd_Ref(x); outs.push_back(x); }
    for (unsigned v = 1; v <= g.M; v++)
        if (val[v] && !is_input[v]) Cudd_RecursiveDeref(m, val[v]);
    st.time = secs(t0, Clock::now());
    return outs;
}

int main(int argc, char **argv) {
    std::string dut, ref, arch = "?", csv; unsigned n = 0; bool track = true;
    for (int i = 1; i < argc; i++) {
        std::string a = argv[i];
        if (a == "--dut") dut = argv[++i]; else if (a == "--ref") ref = argv[++i];
        else if (a == "--n") n = atoi(argv[++i]); else if (a == "--arch") arch = argv[++i];
        else if (a == "--csv") csv = argv[++i]; else if (a == "--no-track") track = false;
        else { std::cerr << "unknown option " << a << "\n"; return 2; }
    }
    if (dut.empty() || ref.empty() || !n) { std::cerr << "usage: pfv_bdd --dut X.aag --ref Y.aag --n N [--arch A] [--csv F] [--no-track]\n"; return 2; }

    Aig gd = parse_aag(dut), gr = parse_aag(ref);
    DdManager *m = Cudd_Init(0, 0, CUDD_UNIQUE_SLOTS, CUDD_CACHE_SLOTS, 0);
    Cudd_AutodynDisable(m);                                   // fixed variable order
    for (unsigned i = 0; i < 2 * n; i++) Cudd_bddIthVar(m, i);   // create a0 b0 a1 b1 ... in this order

    SimStats sd, sr;
    auto od = simulate(m, gd, n, track, sd);
    size_t peak_dut = Cudd_ReadPeakLiveNodeCount(m);
    auto orf = simulate(m, gr, n, false, sr);
    size_t peak_all = Cudd_ReadPeakLiveNodeCount(m);

    auto t0 = Clock::now();
    std::map<std::string, DdNode *> rmap;
    for (unsigned i = 0; i < gr.O; i++) rmap[gr.out_name[i]] = orf[i];
    unsigned checked = 0, bad = 0;
    for (unsigned i = 0; i < gd.O; i++) {
        auto it = rmap.find(gd.out_name[i]);
        if (it == rmap.end()) { std::cerr << "output " << gd.out_name[i] << " missing in reference\n"; bad++; continue; }
        checked++;
        if (od[i] != it->second) { if (bad < 5) std::cerr << "MISMATCH on " << gd.out_name[i] << "\n"; bad++; }
    }
    double t_cmp = secs(t0, Clock::now());
    bool eq = (bad == 0 && checked == n + 1);
    double t_total = sd.time + t_cmp;      // "verification time" = DUT symbolic simulation + comparison (spec BDDs built separately)

    printf("%-15s n=%-6u gates(dut/ref)=%zu/%zu  t_dut=%.3fs t_ref=%.3fs t_cmp=%.4fs  peak_live=%zu  max_bdd=%zu  => %s\n",
           arch.c_str(), n, gd.ands.size(), gr.ands.size(), sd.time, sr.time, t_cmp, peak_dut, sd.max_bdd,
           eq ? "EQUIVALENT" : "NOT EQUIVALENT");
    if (!csv.empty()) {
        bool fresh = !std::ifstream(csv).good();
        std::ofstream f(csv, std::ios::app);
        if (fresh) f << "arch,n,gates_dut,gates_ref,t_dut,t_ref,t_cmp,t_verify,peak_live_dut,peak_live_total,max_bdd_dut,equivalent\n";
        f << arch << "," << n << "," << gd.ands.size() << "," << gr.ands.size() << "," << sd.time << "," << sr.time << ","
          << t_cmp << "," << t_total << "," << peak_dut << "," << peak_all << "," << sd.max_bdd << "," << (eq ? 1 : 0) << "\n";
    }
    Cudd_Quit(m);
    return eq ? 0 : 1;
}

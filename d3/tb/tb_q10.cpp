// Verilator test bench for the serialised decoder's Tiny Tapeout wrapper (tt_um_m05_d3ser). The host waits for ready, presents one
// round for one clock, and repeats; predictions are compared with the C model's (stored in the stimulus file).
#include "Vtt_um_qec_d3ser.h"
#include "verilated.h"
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <vector>
static Vtt_um_qec_d3ser* top;
static unsigned long long clocks = 0;
static inline void tick() { top->clk = 0; top->eval(); top->clk = 1; top->eval(); clocks++; }
int main(int argc, char** argv) {
    Verilated::commandArgs(argc, argv);
    FILE* f = fopen(argv[1], "rb"); if (!f) { printf("no stimulus\n"); return 3; }
    int32_t hdr[2]; if (fread(hdr, 4, 2, f) != 2) return 3;
    int n = hdr[0], h = hdr[1]; int mode = argc > 2 ? atoi(argv[2]) : 0; unsigned rng = 12345u;
    auto rnd = [&]() { rng = rng * 1103515245u + 12345u; return (rng >> 16) & 0x7fff; };
    top = new Vtt_um_qec_d3ser; top->ena = 1; top->rst_n = 0; top->ui_in = 0; top->uio_in = 0;
    tick(); tick(); top->rst_n = 1;
    long mism = 0, novalid = 0, stuck = 0; unsigned long long layers = 0, round_clocks = 0; int lat_max = 0, gap_max = 0;
    std::vector<uint8_t> mem, oth;
    for (int i = 0; i < n; i++) {
        int32_t nl; if (fread(&nl, 4, 1, f) != 1) return 3;
        mem.resize(nl * h); oth.resize(nl * h);
        if (fread(mem.data(), 1, nl * h, f) != (size_t)(nl * h)) return 3;
        if (fread(oth.data(), 1, nl * h, f) != (size_t)(nl * h)) return 3;
        uint8_t exp; if (fread(&exp, 1, 1, f) != 1) return 3;
        top->ui_in = 0; top->uio_in = 4; tick(); if (mode) { int hs = rnd() % 3; for (int q = 0; q < hs; q++) tick(); } top->uio_in = 0; tick();
        unsigned long long c0 = clocks;
        for (int k = 0; k < nl; k++) {
            int g = 0; while (!(top->uo_out & 8) && g < 200) { tick(); g++; }
            if (g >= 200) stuck++;
            if (g > gap_max) gap_max = g;
            uint32_t m = 0, o = 0;
            for (int s = 0; s < h; s++) { m |= (uint32_t)mem[k * h + s] << s; o |= (uint32_t)oth[k * h + s] << s; }
            top->ui_in = m | (o << 4); top->uio_in = 1 | ((k == nl - 1) ? 2 : 0); tick();
            if (mode) { int hold = rnd() % 4; for (int q = 0; q < hold; q++) tick(); }
            top->ui_in = 0; top->uio_in = 0; tick();
            if (mode) { int gap = rnd() % 4; for (int q = 0; q < gap; q++) tick(); }
        }
        round_clocks += clocks - c0;
        int lat = 0; while (!(top->uo_out & 2) && lat < 400) { tick(); lat++; }
        if (!(top->uo_out & 2)) novalid++;
        if ((top->uo_out & 1) != exp) mism++;
        if (lat > lat_max) lat_max = lat;
        layers += nl;
    }
    printf("shots %d layers %llu clocks %llu pred_mismatch %ld missing_valid %ld stuck %ld clocks_per_round %.3f max_wait_for_ready %d eos_to_done_max %d\n",
           n, layers, clocks, mism, novalid, stuck, (double)round_clocks / layers, gap_max, lat_max);
    top->final(); delete top;
    return (mism || novalid || stuck) ? 1 : 0;
}

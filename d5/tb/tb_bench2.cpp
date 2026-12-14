// q15b Verilator bench for benchcore2_<tag> (4 rows of 704 bits per window) (the board shell without the UART bit timing): drives the byte-level host interface
// exactly as the host program would over UART ('Z', 'W'+32 bytes per row, 'C', 'G', 'Q'), one byte per clock, in batches of whole
// shots that fit the record memory (ROWS rows, 512 results, 512 shot logs). Writes OUT.obs, OUT.cyc, OUT.ovf like tb_dec.cpp.
// Prints decode clocks (sum over batches of the run clock counter), the summed window counter, and with pacing the worst lag after
// a window's last round and the worst buffer depth in rounds, both computed from the on-chip timestamps as the host would.
// Usage: Vbench STIM OUT [CPR] [FLAGS]   FLAGS bit0 = paced, bit1 = endless stream (default 2: back to back, stream)
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include "verilated.h"
#include VTOP_H
static VTOP *top; static uint64_t clocks = 0; static std::vector<uint8_t> txbytes;
static void tick() { top->clk = 1; top->eval(); if (top->txv) txbytes.push_back(top->txb); top->clk = 0; top->eval(); clocks++; }
static void sendb(uint8_t b) { top->rxb = b; top->rxv = 1; tick(); top->rxv = 0; }
int main(int argc, char **argv) {
    Verilated::commandArgs(argc, argv);
    FILE *f = fopen(argv[1], "rb"); if (!f) { perror("stim"); return 1; }
    int32_t hdr[3]; if (fread(hdr, 4, 3, f) != 3) return 1;
    int ns = hdr[0], nw = hdr[1], E = hdr[2];
    int cpr = argc > 3 ? atoi(argv[3]) : 44; int flags = argc > 4 ? atoi(argv[4]) : 2;
    std::vector<uint8_t> modes(nw); if (fread(modes.data(), 1, nw, f) != (size_t)nw) return 1;
    size_t rl = 12 + (size_t)E; std::vector<uint8_t> rec((size_t)ns * nw * rl);
    if (fread(rec.data(), 1, rec.size(), f) != rec.size()) { fprintf(stderr, "short read\n"); return 1; }
    fclose(f);
    const int NWD = 4, ROWS = 2048, RBY = 88;
    auto Wn = [&](int w) { return (modes[w] & 4) ? 7 : (modes[w] & 8) ? 6 : 8; };
    long R = 4 * (nw - 1) + Wn(nw - 1);
    int spb = ROWS / (nw * NWD); if (spb * nw > 512) spb = 512 / nw; if (spb > 512) spb = 512;
    std::vector<uint8_t> obs(ns), ovf((size_t)ns * nw); std::vector<uint16_t> cyc((size_t)ns * nw);
    top = new VTOP; top->clk = 0; top->rxv = 0; top->tx_busy = 0; top->eval();
    for (int i = 0; i < 4; i++) tick();
    sendb('C'); sendb((uint8_t)cpr); sendb((uint8_t)flags);
    uint64_t runclk = 0, sumc = 0; long maxlag = 0, maxdepth = 0;
    for (int s0 = 0; s0 < ns; s0 += spb) {
        int s1 = s0 + spb < ns ? s0 + spb : ns, nb = s1 - s0;
        sendb('Z');
        for (int s = s0; s < s1; s++) for (int w = 0; w < nw; w++) {
            std::vector<uint8_t> bytes(NWD * RBY, 0);
            const uint8_t *p = rec.data() + ((size_t)s * nw + w) * rl;
            auto put = [&](int bit, uint32_t val, int n) { for (int b = 0; b < n; b++) if ((val >> b) & 1) bytes[(bit + b) >> 3] |= 1u << ((bit + b) & 7); };
            put(0, modes[w], 4); for (int q = 0; q < 12; q++) put(4 + 8 * q, p[q], 8);
            for (int e = 0; e < E; e++) put(100 + 6 * e, p[12 + e] & 63, 6);
            for (int r = 0; r < NWD; r++) { sendb(0x57); for (int k = 0; k < RBY; k++) sendb(bytes[r * RBY + k]); }
        }
        sendb('G'); sendb('Q');
        int nlog = (flags & 2) ? 1 : nb; size_t want = (size_t)nb * nw * 8 + (size_t)nlog * 4 + 8;
        txbytes.clear(); long guard = 0;
        while (txbytes.size() < want) { tick(); if (++guard > 50000000) { fprintf(stderr, "hang in batch at shot %d (got %zu of %zu bytes)\n", s0, txbytes.size(), want); return 2; } }
        auto u32 = [&](size_t o) { return (uint32_t)txbytes[o] | ((uint32_t)txbytes[o+1] << 8) | ((uint32_t)txbytes[o+2] << 16) | ((uint32_t)txbytes[o+3] << 24); };
        size_t tr = (size_t)nb * nw * 8 + (size_t)nlog * 4;
        uint32_t rc = u32(tr); int gotw = txbytes[tr+4] | (txbytes[tr+5] << 8), gotl = txbytes[tr+6] | (txbytes[tr+7] << 8);
        if (gotw != nb * nw || gotl != nlog) { fprintf(stderr, "count mismatch: windows %d/%d logs %d/%d\n", gotw, nb * nw, gotl, nlog); return 3; }
        runclk += rc;
        for (int k = 0; k < nb * nw; k++) {
            uint32_t tres = u32((size_t)k * 8) - 2, dq = u32((size_t)k * 8 + 4);  // result appears 2 clocks after the window's last clock
            int s = s0 + k / nw, w = k % nw; size_t idx = (size_t)s * nw + w;
            cyc[idx] = dq & 0xFFFF; ovf[idx] = (dq >> 30) & 1; sumc += cyc[idx];
            if (w == nw - 1) obs[s] = (dq >> 31) & 1;
            if (flags & 1) {
                uint64_t t0 = (flags & 2) ? (uint64_t)u32((size_t)nb * nw * 8) + (uint64_t)(s - s0) * R * cpr : u32((size_t)nb * nw * 8 + (size_t)(s - s0) * 4);
                long lag = (long)((int64_t)tres - (int64_t)(t0 + (uint64_t)cpr * (4 * w + Wn(w))));
                long depth = (long)(((int64_t)tres - (int64_t)t0) / cpr) - 4 * w;
                if (lag > maxlag) maxlag = lag; if (depth > maxdepth) maxdepth = depth;
            }
        }
    }
    char fn[4096];
    snprintf(fn, sizeof fn, "%s.obs", argv[2]); FILE *o = fopen(fn, "wb"); fwrite(obs.data(), 1, ns, o); fclose(o);
    snprintf(fn, sizeof fn, "%s.cyc", argv[2]); o = fopen(fn, "wb"); fwrite(cyc.data(), 2, cyc.size(), o); fclose(o);
    snprintf(fn, sizeof fn, "%s.ovf", argv[2]); o = fopen(fn, "wb"); fwrite(ovf.data(), 1, ovf.size(), o); fclose(o);
    printf("shots %d windows %d sim clocks %llu counter sum %llu extra per window %.4f max_lag_clocks %ld max_depth_rounds %ld\n", ns, ns * nw,
           (unsigned long long)runclk, (unsigned long long)sumc, ((double)runclk - (double)sumc) / (ns * nw), maxlag, maxdepth);
    delete top; return 0;
}

#include "bank.hpp"
// Two deterministic hash coordinates for matching the identical ordered row across distinct anchors.
int main(int argc, char **argv) {
    if (argc != 2)
        throw std::runtime_error("usage: signatures BANK_DIR");
    fs::path d = argv[1];
    std::ifstream f(d / "bank.bin", std::ios::binary);
    std::ofstream out(d / "signatures.bin", std::ios::binary);
    unsigned n = read_one<uint32_t>(f);
    for (unsigned i = 0; i < n; ++i) {
        auto g = restore(f);
        for (const auto &r : g.p.rows) {
            uint64_t a = 1469598103934665603ULL, b = 0x9e3779b97f4a7c15ULL;
            for (Id id : r.targets) {
                a = (a ^ id) * 1099511628211ULL;
                b ^= uint64_t(id) + 0x9e3779b97f4a7c15ULL + (b << 6) + (b >> 2);
            }
            write_one(out, a);
            write_one(out, b);
        }
    }
    if (!out)
        throw std::runtime_error("signature write failure");
}

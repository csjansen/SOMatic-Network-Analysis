// Region properties and statistics that MotifZScore and MotifChange share.
// Copyright (C) 2020 Camden Sinclair Jansen.
#pragma once

#include <algorithm>
#include <cctype>
#include <cmath>
#include <string>
#include <unordered_map>
#include <vector>

#include "text.hpp"

namespace somatic {

struct Composition {
    int length = 0, gc = 0, cpg = 0;
    double gcShare() const { return length ? gc / double(length) : 0; }
    double cpgShare() const { return length ? cpg / double(length) : 0; }
};

// Per sequence name, such as chr1:100-300.
inline std::unordered_map<std::string, Composition> readCompositions(const std::string& path) {
    std::unordered_map<std::string, Composition> all;
    Composition* now = nullptr;
    char previous = 0;
    LineReader reader(path);
    for (std::string line; reader.next(line);) {
        if (!line.empty() && line[0] == '>') {
            now = &all[line.substr(1, line.find_first_of(" \t") - 1)];
            *now = {};
            previous = 0;
        } else if (now) {
            for (const char letter : line) {
                const char c = char(std::toupper(static_cast<unsigned char>(letter)));
                ++now->length;
                now->gc += c == 'G' || c == 'C';
                now->cpg += previous == 'C' && c == 'G';
                previous = c;
            }
        }
    }
    return all;
}

inline std::string regionName(const std::string& chrom, int start, int stop) {
    return chrom + ':' + std::to_string(start) + '-' + std::to_string(stop);
}

// Divides values into `bins` groups of about the same size. Equal values
// always share a bin.
inline std::vector<int> quantileBins(const std::vector<double>& values, int bins) {
    std::vector<double> sorted = values;
    std::sort(sorted.begin(), sorted.end());
    std::vector<int> bin(values.size());
    for (size_t i = 0; i < values.size(); ++i) {
        const size_t below = size_t(std::lower_bound(sorted.begin(), sorted.end(), values[i]) - sorted.begin());
        bin[i] = int(below * size_t(bins) / values.size());
    }
    return bin;
}

// The chances of 0, 1, 2... marked items among `drawn` items, taken at random
// from `all` items of which `marked` are marked (hypergeometric).
inline std::vector<double> hypergeometric(int drawn, int marked, int all) {
    static const std::vector<double> logFactorials = [] {
        std::vector<double> table(1 << 20);
        for (size_t i = 1; i < table.size(); ++i) table[i] = table[i - 1] + std::log(double(i));
        return table;
    }();
    const auto logFactorial = [&](int n) {
        return size_t(n) < logFactorials.size() ? logFactorials[size_t(n)] : 0.5 * std::log(6.283185307179586 * n) + n * std::log(double(n)) - n + 1 / (12.0 * n);
    };
    const auto choose = [&](int n, int k) { return logFactorial(n) - logFactorial(k) - logFactorial(n - k); };
    std::vector<double> chances(size_t(std::min(drawn, marked)) + 1, 0.0);
    for (int k = std::max(0, drawn + marked - all); k < int(chances.size()); ++k)
        chances[size_t(k)] = std::exp(choose(marked, k) + choose(all - marked, drawn - k) - choose(all, drawn));
    return chances;
}

// The chances for the sum of two independent counts.
inline std::vector<double> addCounts(const std::vector<double>& a, const std::vector<double>& b) {
    std::vector<double> sum(a.size() + b.size() - 1, 0.0);
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i] > 0)
            for (size_t j = 0; j < b.size(); ++j) sum[i + j] += a[i] * b[j];
    return sum;
}

// Benjamini and Hochberg: the false discovery rate at which each p value passes.
inline std::vector<double> falseDiscoveryRates(const std::vector<double>& p) {
    std::vector<size_t> order(p.size());
    for (size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return p[a] < p[b]; });
    std::vector<double> rates(p.size());
    double lowest = 1;
    for (size_t i = order.size(); i-- > 0;) {
        lowest = std::min(lowest, p[order[i]] * double(p.size()) / double(i + 1));
        rates[order[i]] = lowest;
    }
    return rates;
}

}  // namespace somatic

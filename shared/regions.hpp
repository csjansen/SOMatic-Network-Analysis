// Linked regions (Combo_<i>_<j> files from SOMatic) and fast overlap search.
// Copyright (C) 2020 Camden Sinclair Jansen.
#pragma once

#include <algorithm>
#include <filesystem>
#include <string>
#include <unordered_map>
#include <vector>

#include "text.hpp"

namespace somatic {

// One line of a Combo file: a region and one gene it is linked to.
struct Link {
    std::string chrom;
    int start = 0;
    int stop = 0;
    std::string gene;
};

// `folder` may be given with or without the slash at its end.
inline std::string comboPrefix(const std::string& folder) {
    const bool addSlash = folder.back() != '/' && std::filesystem::is_directory(folder);
    return folder + (addSlash ? "/Combo_" : "Combo_");
}

// Returns no links when the file doesn't exist: SOMatic doesn't have to write
// one for every pair of metaclusters.
inline std::vector<Link> readCombo(const std::string& prefix, int i, int j) {
    const std::string path = prefix + std::to_string(i) + '_' + std::to_string(j);
    std::vector<Link> links;
    if (!std::filesystem::exists(path)) return links;
    LineReader reader(path);
    for (std::string line; reader.next(line);) {
        const auto fields = splitView(line, '\t');
        if (fields.empty()) continue;
        if (fields.size() < 4) throw Error(path + " needs four columns: chromosome, start, stop, gene");
        links.push_back({std::string(fields[0]), static_cast<int>(parseInteger(fields[1], "a start in " + path)),
                         static_cast<int>(parseInteger(fields[2], "a stop in " + path)), std::string(fields[3])});
    }
    return links;
}

// Finds the stored intervals that overlap a query without looking at them all.
class IntervalIndex {
public:
    void add(const std::string& chrom, int start, int stop, size_t id) {
        byChrom_[chrom].push_back({start, stop, stop, id});
    }

    void build() {
        for (auto& [chrom, list] : byChrom_) {
            std::sort(list.begin(), list.end(), [](const Entry& a, const Entry& b) { return a.start < b.start; });
            for (size_t i = 1; i < list.size(); ++i) list[i].furthest = std::max(list[i].furthest, list[i - 1].furthest);
        }
    }

    // Calls visit(id, start, stop) for each overlap, in no particular order.
    // Intervals that only share an end point count as overlapping.
    template <typename Visit>
    void overlaps(const std::string& chrom, int start, int stop, Visit visit) const {
        const auto found = byChrom_.find(chrom);
        if (found == byChrom_.end()) return;
        const auto& list = found->second;
        auto it = std::upper_bound(list.begin(), list.end(), stop, [](int value, const Entry& e) { return value < e.start; });
        while (it != list.begin()) {
            --it;
            if (it->furthest < start) break;  // nothing further left reaches this far
            if (it->stop >= start) visit(it->id, it->start, it->stop);
        }
    }

private:
    struct Entry {
        int start, stop, furthest;  // furthest: the largest stop up to here
        size_t id;
    };
    std::unordered_map<std::string, std::vector<Entry>> byChrom_;
};

}  // namespace somatic

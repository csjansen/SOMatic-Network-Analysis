// Finds the motifs that are enriched in each pair of linked metaclusters.
// Copyright (C) 2020 Camden Sinclair Jansen.

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <map>
#include <unordered_map>
#include <utility>

#include "args.hpp"
#include "parallel.hpp"
#include "regions.hpp"

using namespace somatic;

namespace {

const char* const usage =
    "Usage: MotifZScore -Metacluster1 <n> -Metacluster2 <n> -FusionBreakup <folder> -Analysis <name>\n"
    "                   -ZScoreOutput <file> -AllOutput <file> [options]\n"
    "  -Metacluster1   number of metaclusters in SOM 1\n"
    "  -Metacluster2   number of metaclusters in SOM 2\n"
    "  -FusionBreakup  folder with the Combo_ files from SOMatic's Link script\n"
    "  -Analysis       start of the FIMO folder names, as in <name>_0_0_fimo\n"
    "  -ZScoreOutput   the enriched motifs go here\n"
    "  -AllOutput      every motif in every pair goes here\n"
    "Options:\n"
    "  -pval           p value cutoff, corrected for the number of pairs <no cutoff: every z score above 0>\n"
    "  -Fimo           4.12 to read fimo.txt only <fimo.tsv, or fimo.txt where there is none>\n"
    "  -Threads        <all cores>\n";

// A motif match inside a linked region.
struct Site {
    int motif;
    int region;
    int start;
    int stop;
    char strand;
};

struct Pair {
    std::vector<std::string> chroms;  // of each distinct region
    std::vector<std::string> motifs;  // in the order FIMO lists them
    std::vector<Site> sites;          // by motif, then region
    std::vector<double> share;        // per motif: the share of genes with a match
    bool fimoFound = false;
};

// Where FIMO puts each value. Old versions have no motif_alt_id column.
struct Columns {
    size_t sequence = 2, start = 3, stop = 4, strand = 5;

    explicit Columns(const std::string& header) {
        const auto names = splitView(header, '\t');
        for (size_t i = 0; i < names.size(); ++i)
            if (names[i] == "sequence_name" || names[i] == "sequence name") {
                sequence = i;
                start = i + 1;
                stop = i + 2;
                strand = i + 3;
            }
    }
};

std::string fimoFile(const std::string& folder, bool oldVersion) {
    const std::string tsv = folder + "/fimo.tsv", txt = folder + "/fimo.txt";
    return oldVersion || !std::filesystem::exists(tsv) ? txt : tsv;
}

Pair readPair(const std::vector<Link>& links, const std::string& fimoPath) {
    Pair pair;

    // Combo files repeat a region once for each of its genes.
    std::map<std::tuple<std::string, int, int>, int> regionIds;
    std::unordered_map<std::string, int> geneIds;
    std::vector<std::vector<int>> genesOf;
    IntervalIndex index;
    for (const Link& link : links) {
        const auto [region, isNew] = regionIds.try_emplace({link.chrom, link.start, link.stop}, int(genesOf.size()));
        if (isNew) {
            index.add(link.chrom, link.start, link.stop, genesOf.size());
            pair.chroms.push_back(link.chrom);
            genesOf.emplace_back();
        }
        genesOf[region->second].push_back(geneIds.try_emplace(link.gene, int(geneIds.size())).first->second);
    }
    index.build();

    if (!std::filesystem::exists(fimoPath)) return pair;
    pair.fimoFound = true;
    LineReader reader(fimoPath);
    std::string line;
    reader.next(line);
    const Columns columns(line);
    std::unordered_map<std::string, int> motifIds;
    while (reader.next(line)) {
        if (line.empty() || line[0] == '#') continue;
        const auto fields = splitView(line, '\t');
        if (fields.size() < columns.sequence + 7) continue;
        const int motif = motifIds.try_emplace(std::string(fields[0]), int(pair.motifs.size())).first->second;
        if (motif == int(pair.motifs.size())) pair.motifs.emplace_back(fields[0]);
        const int start = int(parseInteger(fields[columns.start], "a start in " + fimoPath));
        const int stop = int(parseInteger(fields[columns.stop], "a stop in " + fimoPath));
        const char strand = fields[columns.strand].empty() ? '.' : fields[columns.strand][0];
        index.overlaps(std::string(fields[columns.sequence]), start, stop, [&](size_t region, int from, int to) {
            if (from <= start && stop <= to) pair.sites.push_back({motif, int(region), start, stop, strand});
        });
    }
    std::stable_sort(pair.sites.begin(), pair.sites.end(), [](const Site& a, const Site& b) {
        return a.motif != b.motif ? a.motif < b.motif : a.region < b.region;
    });

    std::vector<int> genesHit(pair.motifs.size()), lastMotif(geneIds.size(), -1);
    for (size_t i = 0; i < pair.sites.size(); ++i) {
        const Site& site = pair.sites[i];
        if (i > 0 && pair.sites[i - 1].motif == site.motif && pair.sites[i - 1].region == site.region) continue;
        for (int gene : genesOf[site.region])
            if (std::exchange(lastMotif[gene], site.motif) != site.motif) ++genesHit[site.motif];
    }
    for (int hits : genesHit) pair.share.push_back(hits ? hits / double(geneIds.size()) : 0);
    return pair;
}

// The z score that a normal value exceeds with probability p.
double zCutoff(double p) {
    double low = -40, high = 40;
    for (int i = 0; i < 200; ++i) {
        const double middle = (low + high) / 2;
        (std::erfc(middle / std::sqrt(2.0)) / 2 > p ? low : high) = middle;
    }
    return high;
}

std::string text(double value) {
    char buffer[32];
    std::snprintf(buffer, sizeof buffer, "%g", value);
    return buffer;
}

}  // namespace

int main(int argc, char** argv) {
    return runTool(argc, usage, [&] {
        const Args args(argc, argv, {"-Metacluster1", "-Metacluster2", "-FusionBreakup", "-Analysis", "-ZScoreOutput",
                                     "-AllOutput", "-pval", "-Fimo", "-Threads"});
        const int count1 = args.requiredPositive("-Metacluster1"), count2 = args.requiredPositive("-Metacluster2");
        const std::string combos = comboPrefix(args.required("-FusionBreakup")), analysis = args.required("-Analysis");
        const bool oldFimo = args.text("-Fimo") == "4.12";
        const size_t pairCount = size_t(count1) * count2;

        double cutoff = 0;
        if (const double p = args.number("-pval", 0.0); p > 0) cutoff = zCutoff(p / double(pairCount));
        auto enriched = openForWriting(args.required("-ZScoreOutput")), all = openForWriting(args.required("-AllOutput"));

        std::vector<Pair> pairs(pairCount);
        parallelFor(pairCount, args.threads(), [&](size_t p) {
            const int i = int(p / count2), j = int(p % count2);
            const std::string folder = analysis + '_' + std::to_string(i) + '_' + std::to_string(j) + "_fimo";
            pairs[p] = readPair(readCombo(combos, i, j), fimoFile(folder, oldFimo));
        });

        // Number the motifs in the order in which they first turn up.
        std::vector<std::string> motifs;
        std::unordered_map<std::string, size_t> motifIds;
        size_t withRegions = 0, withoutFimo = 0, withFimo = 0;
        for (const Pair& pair : pairs) {
            withRegions += !pair.chroms.empty();
            withFimo += pair.fimoFound;
            withoutFimo += !pair.chroms.empty() && !pair.fimoFound;
            for (const auto& motif : pair.motifs)
                if (motifIds.try_emplace(motif, motifs.size()).second) motifs.push_back(motif);
        }
        if (!withRegions) throw Error("No linked regions in " + combos + "0_0 and the files after it. Check -FusionBreakup");
        if (!withFimo) throw Error("No FIMO results in " + analysis + "_0_0_fimo and the folders after it. Check -Analysis");
        if (withoutFimo)
            std::cerr << "Warning: " << withoutFimo << " pairs have regions but no FIMO results. They count as having no motifs\n";

        // local[motif][pair]: the motif's number within that pair, or -1
        std::vector<std::vector<int>> local(motifs.size(), std::vector<int>(pairCount, -1));
        std::vector<std::vector<size_t>> firstSite(pairCount);
        for (size_t p = 0; p < pairCount; ++p) {
            for (size_t m = 0; m < pairs[p].motifs.size(); ++m) local[motifIds.at(pairs[p].motifs[m])][p] = int(m);
            firstSite[p].assign(pairs[p].motifs.size() + 1, 0);
            for (const Site& site : pairs[p].sites) ++firstSite[p][site.motif + 1];
            for (size_t m = 1; m < firstSite[p].size(); ++m) firstSite[p][m] += firstSite[p][m - 1];
        }

        size_t found = 0;
        for (size_t motif = 0; motif < motifs.size(); ++motif) {
            const auto shareIn = [&](size_t p) { return local[motif][p] < 0 ? 0 : pairs[p].share[local[motif][p]]; };
            double total = 0;
            bool varies = false;
            for (size_t p = 0; p < pairCount; ++p) {
                total += shareIn(p);
                varies |= shareIn(p) != shareIn(0);
            }
            const double average = total / double(withRegions), variance = average * (1 - average);
            for (size_t p = 0; p < pairCount; ++p) {
                const size_t regions = pairs[p].chroms.size();
                const double share = shareIn(p);
                const double z = varies && variance > 0 ? (share - average) / std::sqrt(variance / double(regions)) : 0;

                std::string sites;
                if (const int m = local[motif][p]; m >= 0)
                    for (size_t s = firstSite[p][m]; s < firstSite[p][m + 1]; ++s) {
                        const Site& site = pairs[p].sites[s];
                        sites += '\t' + pairs[p].chroms[site.region] + ':' + std::to_string(site.start) + '-' +
                                 std::to_string(site.stop) + '-' + site.strand;
                    }
                const std::string start = motifs[motif] + '\t' + std::to_string(p / count2) + '\t' +
                                          std::to_string(p % count2) + '\t' + text(share) + '\t' + text(z);
                if (z > cutoff) {
                    enriched << start << sites << '\n';
                    ++found;
                }
                all << start << '\t' << text(average) << '\t' << regions << sites << '\n';
            }
        }
        std::cout << motifs.size() << " motifs in " << withRegions << " pairs of metaclusters with linked regions\n"
                  << found << " enriched, with a z score above " << text(cutoff) << std::endl;
    });
}

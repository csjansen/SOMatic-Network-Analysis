// Finds the motifs that are enriched in each pair of linked metaclusters.
// Copyright (C) 2020 Camden Sinclair Jansen.

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <map>
#include <memory>
#include <set>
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
    "  -Test           exact or zscore, the calculation used until 2026 <exact>\n"
    "  -Group          for the exact test, where to look for enrichment: 1 or 2 for the metaclusters of that SOM,\n"
    "                  or pair for each pair of metaclusters <1>\n"
    "  -pval           exact: the false discovery rate to accept <no cutoff: every motif with a site>\n"
    "                  zscore: p value cutoff, corrected for the number of pairs <no cutoff: every z score above 0>\n"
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
    std::vector<std::pair<int, int>> spans;  // start and stop of each distinct region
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

// Calls visit(motif, chromosome, start, stop, strand) for each line of a FIMO file.
template <typename Visit>
void readFimo(const std::string& fimoPath, Visit visit) {
    LineReader reader(fimoPath);
    std::string line;
    reader.next(line);
    const Columns columns(line);
    while (reader.next(line)) {
        if (line.empty() || line[0] == '#') continue;
        const auto fields = splitView(line, '\t');
        if (fields.size() < columns.sequence + 7) continue;
        const int start = int(parseInteger(fields[columns.start], "a start in " + fimoPath));
        const int stop = int(parseInteger(fields[columns.stop], "a stop in " + fimoPath));
        visit(std::string(fields[0]), std::string(fields[columns.sequence]), start, stop,
              fields[columns.strand].empty() ? '.' : fields[columns.strand][0]);
    }
}

// The matches of one search of all regions together (MotifSearchLMs.sh -Together).
struct SharedSearch {
    struct Match {
        std::string motif;
        char strand;
    };
    std::vector<Match> matches;
    IntervalIndex index;

    explicit SharedSearch(const std::string& fimoPath) {
        // A site in two overlapping regions is listed twice.
        std::set<std::tuple<std::string, std::string, int, int, char>> seen;
        readFimo(fimoPath, [&](const std::string& motif, const std::string& chrom, int start, int stop, char strand) {
            if (!seen.emplace(motif, chrom, start, stop, strand).second) return;
            index.add(chrom, start, stop, matches.size());
            matches.push_back({motif, strand});
        });
        index.build();
    }
};

Pair readPair(const std::vector<Link>& links, const std::string& fimoPath, const SharedSearch* shared) {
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
            pair.spans.emplace_back(link.start, link.stop);
            genesOf.emplace_back();
        }
        genesOf[region->second].push_back(geneIds.try_emplace(link.gene, int(geneIds.size())).first->second);
    }
    index.build();

    std::unordered_map<std::string, int> motifIds;
    const auto numberOf = [&](const std::string& name) {
        const auto [motif, isNew] = motifIds.try_emplace(name, int(pair.motifs.size()));
        if (isNew) pair.motifs.push_back(name);
        return motif->second;
    };
    if (shared) {
        pair.fimoFound = true;
        for (size_t region = 0; region < pair.chroms.size(); ++region) {
            const auto [from, to] = pair.spans[region];
            const int first = from, last = to;
            shared->index.overlaps(pair.chroms[region], first, last, [&](size_t id, int start, int stop) {
                if (first <= start && stop <= last)
                    pair.sites.push_back({numberOf(shared->matches[id].motif), int(region), start, stop, shared->matches[id].strand});
            });
        }
    } else {
        if (!std::filesystem::exists(fimoPath)) return pair;
        pair.fimoFound = true;
        readFimo(fimoPath, [&](const std::string& name, const std::string& chrom, int start, int stop, char strand) {
            const int motif = numberOf(name);
            index.overlaps(chrom, start, stop, [&](size_t region, int from, int to) {
                if (from <= start && stop <= to) pair.sites.push_back({motif, int(region), start, stop, strand});
            });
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

// The chance of `hits` or more marked regions among `drawn` regions, taken at
// random from `all` regions of which `marked` are marked (hypergeometric).
double atLeast(int hits, int drawn, int marked, int all) {
    if (hits <= std::max(0, drawn + marked - all)) return 1;
    const auto choose = [](int n, int k) { return std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0); };
    double sum = 0;
    for (int k = std::min(drawn, marked); k >= hits; --k)
        sum += std::exp(choose(marked, k) + choose(all - marked, drawn - k) - choose(all, drawn));
    return std::min(1.0, sum);
}

// Benjamini and Hochberg: the false discovery rate at which each p value passes.
std::vector<double> falseDiscoveryRates(const std::vector<double>& p) {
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

// What the exact test finds. Every region counts once, however many genes or
// pairs it is in, and is compared with all the linked regions.
struct Enrichment {
    size_t groups = 0, regions = 0;
    std::vector<int> groupSize;                 // regions per group
    std::vector<double> average;                // per motif: the share of all regions with a match
    std::vector<std::vector<double>> share, rate;  // [motif][group]

    Enrichment(const std::vector<Pair>& pairs, const std::vector<std::string>& motifs,
               const std::unordered_map<std::string, size_t>& motifIds, size_t groupCount,
               const std::vector<size_t>& groupOf)
        : groups(groupCount), groupSize(groupCount), average(motifs.size()),
          share(motifs.size(), std::vector<double>(groupCount)), rate(motifs.size(), std::vector<double>(groupCount, 1)) {
        std::map<std::tuple<std::string, int, int>, size_t> regionIds;
        std::vector<std::set<size_t>> inGroup(groups);
        std::vector<std::vector<size_t>> ids(pairs.size());
        for (size_t p = 0; p < pairs.size(); ++p)
            for (size_t r = 0; r < pairs[p].chroms.size(); ++r) {
                const auto [start, stop] = pairs[p].spans[r];
                ids[p].push_back(regionIds.try_emplace({pairs[p].chroms[r], start, stop}, regionIds.size()).first->second);
                inGroup[groupOf[p]].insert(ids[p].back());
            }
        regions = regionIds.size();
        for (size_t g = 0; g < groups; ++g) groupSize[g] = int(inGroup[g].size());

        std::vector<std::vector<std::pair<size_t, size_t>>> hits(motifs.size());  // group and region
        for (size_t p = 0; p < pairs.size(); ++p)
            for (const Site& site : pairs[p].sites)
                hits[motifIds.at(pairs[p].motifs[site.motif])].emplace_back(groupOf[p], ids[p][site.region]);

        std::vector<double> chances;
        for (size_t m = 0; m < motifs.size(); ++m) {
            std::sort(hits[m].begin(), hits[m].end());
            hits[m].erase(std::unique(hits[m].begin(), hits[m].end()), hits[m].end());
            std::set<size_t> marked;
            std::vector<int> count(groups);
            for (const auto& [group, region] : hits[m]) marked.insert(region), ++count[group];
            average[m] = double(marked.size()) / double(regions);
            for (size_t g = 0; g < groups; ++g) {
                if (!groupSize[g]) continue;
                share[m][g] = count[g] / double(groupSize[g]);
                chances.push_back(atLeast(count[g], groupSize[g], int(marked.size()), int(regions)));
            }
        }
        const auto rates = falseDiscoveryRates(chances);
        size_t next = 0;
        for (size_t m = 0; m < motifs.size(); ++m)
            for (size_t g = 0; g < groups; ++g)
                if (groupSize[g]) rate[m][g] = rates[next++];
    }
};

std::string text(double value) {
    char buffer[32];
    std::snprintf(buffer, sizeof buffer, "%g", value);
    return buffer;
}

}  // namespace

int main(int argc, char** argv) {
    return runTool(argc, usage, [&] {
        const Args args(argc, argv, {"-Metacluster1", "-Metacluster2", "-FusionBreakup", "-Analysis", "-ZScoreOutput",
                                     "-AllOutput", "-pval", "-Fimo", "-Threads", "-Test", "-Group"});
        const int count1 = args.requiredPositive("-Metacluster1"), count2 = args.requiredPositive("-Metacluster2");
        const std::string combos = comboPrefix(args.required("-FusionBreakup")), analysis = args.required("-Analysis");
        const bool oldFimo = args.text("-Fimo") == "4.12";
        const size_t pairCount = size_t(count1) * count2;

        const std::string test = args.text("-Test", "exact"), group = args.text("-Group", test == "exact" ? "1" : "pair");
        if (test != "exact" && test != "zscore") throw Error("-Test must be exact or zscore");
        if (group != "1" && group != "2" && group != "pair") throw Error("-Group must be 1, 2 or pair");
        if (test == "zscore" && group != "pair") throw Error("-Test zscore only works with -Group pair");

        const double pval = args.number("-pval", 0.0);
        const double cutoff = pval > 0 ? zCutoff(pval / double(pairCount)) : 0;
        auto enriched = openForWriting(args.required("-ZScoreOutput")), all = openForWriting(args.required("-AllOutput"));

        std::unique_ptr<SharedSearch> shared;
        if (const std::string path = fimoFile(analysis + "_all_fimo", oldFimo); std::filesystem::exists(path))
            shared = std::make_unique<SharedSearch>(path);

        std::vector<Pair> pairs(pairCount);
        parallelFor(pairCount, args.threads(), [&](size_t p) {
            const int i = int(p / count2), j = int(p % count2);
            const std::string folder = analysis + '_' + std::to_string(i) + '_' + std::to_string(j) + "_fimo";
            pairs[p] = readPair(readCombo(combos, i, j), fimoFile(folder, oldFimo), shared.get());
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

        const auto sitesOf = [&](size_t motif, size_t p) {
            std::string sites;
            if (const int m = local[motif][p]; m >= 0)
                for (size_t s = firstSite[p][m]; s < firstSite[p][m + 1]; ++s) {
                    const Site& site = pairs[p].sites[s];
                    sites += '\t' + pairs[p].chroms[site.region] + ':' + std::to_string(site.start) + '-' +
                             std::to_string(site.stop) + '-' + site.strand;
                }
            return sites;
        };
        const auto startOf = [&](size_t motif, size_t p, double share, double score) {
            return motifs[motif] + '\t' + std::to_string(p / count2) + '\t' + std::to_string(p % count2) + '\t' +
                   text(share) + '\t' + text(score);
        };

        size_t found = 0;
        if (test == "exact") {
            std::vector<size_t> groupOf(pairCount);
            for (size_t p = 0; p < pairCount; ++p) groupOf[p] = group == "1" ? p / count2 : group == "2" ? p % count2 : p;
            const size_t groups = group == "1" ? count1 : group == "2" ? count2 : pairCount;
            const Enrichment result(pairs, motifs, motifIds, groups, groupOf);
            const double accepted = pval > 0 ? pval : 1;
            for (size_t motif = 0; motif < motifs.size(); ++motif) {
                for (size_t g = 0; g < groups; ++g) found += result.share[motif][g] > 0 && result.rate[motif][g] <= accepted;
                for (size_t p = 0; p < pairCount; ++p) {
                    const size_t g = groupOf[p];
                    const std::string start = startOf(motif, p, result.share[motif][g], result.rate[motif][g]), sites = sitesOf(motif, p);
                    if (!sites.empty() && result.rate[motif][g] <= accepted) enriched << start << sites << '\n';
                    all << start << '\t' << text(result.average[motif]) << '\t' << result.groupSize[g] << sites << '\n';
                }
            }
            std::cout << motifs.size() << " motifs in " << result.regions << " linked regions\n"
                      << found << " enriched in a " << (group == "pair" ? "pair of metaclusters" : "metacluster of SOM " + group)
                      << ", at a false discovery rate of " << text(accepted) << std::endl;
            return;
        }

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

                const std::string start = startOf(motif, p, share, z), sites = sitesOf(motif, p);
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

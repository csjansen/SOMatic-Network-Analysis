// Finds the motifs that are more common in regions that open or close between
// two groups of cells.
// Copyright (C) 2020 Camden Sinclair Jansen.

#include <cmath>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <unordered_map>

#include "args.hpp"
#include "parallel.hpp"
#include "regions.hpp"
#include "stats.hpp"

using namespace somatic;

namespace {

const char* const usage =
    "Usage: MotifChange -Matrix <file> -SampleList <file> -Before <text> -After <text> -Fasta <file>\n"
    "                   -FimoFile <file> -Output <file> [options]\n"
    "  -Matrix         one line per region: chr1:100-300, then a value per cell. A region is open where it is above 0\n"
    "  -SampleList     the names of the cells, one per line\n"
    "  -Before, -After a piece of text that is in the names of the cells of each group, such as 0h and 24h\n"
    "  -Fasta          the sequences of the regions, for their GC content and length\n"
    "  -FimoFile       the motif matches of one FIMO search of all the regions\n"
    "  -Output         a table of all motifs goes here\n"
    "Options:\n"
    "  -Batches        pieces of text that tell replicates apart, such as r1,r2\n"
    "  -pval           the false discovery rate to accept <.05>\n"
    "  -MinShare       skip motifs with a match in a smaller share of the regions <.005>\n"
    "  -Shuffles       times to shuffle the cells, to measure how far chance alone gets <200>\n"
    "  -Seed           for the shuffles <1>\n"
    "  -Threads        <all cores>\n"
    "To write the enriched motifs for MakeNetwork too:\n"
    "  -Metacluster1, -Metacluster2, -FusionBreakup  as for MotifZScore\n"
    "  -ZScoreOutput   per pair of metaclusters, the sites in regions that change in the direction of the motif\n"
    "  -MinChange      how clearly a region must change, as a z score <1.645>\n";

struct Site {
    size_t region;
    int start, stop;
    char strand;
};

std::string text(double value) {
    char buffer[32];
    std::snprintf(buffer, sizeof buffer, "%g", value);
    return buffer;
}

double dot(const std::vector<double>& a, const std::vector<double>& b) {
    double sum = 0;
    for (size_t i = 0; i < a.size(); ++i) sum += a[i] * b[i];
    return sum;
}

double p2(double z) { return std::erfc(std::fabs(z) / std::sqrt(2.0)); }

// Removes from a column all that the region properties explain.
class Adjustment {
public:
    explicit Adjustment(size_t rows) : rows_(rows) { addColumn(std::vector<double>(rows, 1.0)); }

    // One column per bin, so that the effect need not be a straight line.
    void addBins(const std::vector<double>& values, int bins) {
        const auto bin = quantileBins(values, bins);
        for (int b = 1; b < bins; ++b) {
            std::vector<double> column(rows_);
            for (size_t i = 0; i < rows_; ++i) column[i] = bin[i] == b;
            addColumn(std::move(column));
        }
    }

    void remove(std::vector<double>& column) const {
        for (int twice = 0; twice < 2; ++twice)  // the second round clears up rounding errors
            for (const auto& basis : basis_) {
                const double part = dot(basis, column);
                for (size_t i = 0; i < rows_; ++i) column[i] -= part * basis[i];
            }
    }

    double freedom() const { return double(rows_) - double(basis_.size()) - 1; }

private:
    void addColumn(std::vector<double> column) {
        const double before = std::sqrt(dot(column, column));
        remove(column);
        const double after = std::sqrt(dot(column, column));
        if (after <= 1e-8 * std::max(1.0, before)) return;  // nothing new
        for (double& value : column) value /= after;
        basis_.push_back(std::move(column));
    }

    size_t rows_;
    std::vector<std::vector<double>> basis_;
};

struct Cells {
    std::vector<char> group;  // 0 before, 1 after, -1 neither
    std::vector<int> batch;
};

// Per region, how much more often it is open afterwards, as a z score. Cells
// count by the number of regions that are open in them.
std::vector<double> change(const std::vector<std::vector<int>>& open, const std::vector<double>& depth, const std::vector<char>& group) {
    double before = 0, after = 0;
    for (size_t c = 0; c < depth.size(); ++c) (group[c] == 0 ? before : after) += group[c] < 0 ? 0 : depth[c];
    const double share = after / (before + after);
    std::vector<double> result(open.size());
    for (size_t r = 0; r < open.size(); ++r) {
        double total = 0, late = 0;
        for (const int c : open[r]) {
            total += group[size_t(c)] >= 0;
            late += group[size_t(c)] == 1;
        }
        result[r] = (late - total * share) / std::sqrt(std::max(total, 1.0) * share * (1 - share));
    }
    return result;
}

std::vector<std::string> readNames(const std::string& path) {
    std::vector<std::string> names;
    LineReader reader(path);
    for (std::string line; reader.next(line);)
        if (!line.empty()) names.push_back(line.substr(0, line.find('\t')));
    return names;
}

}  // namespace

int main(int argc, char** argv) {
    return runTool(argc, usage, [&] {
        const Args args(argc, argv, {"-Matrix", "-SampleList", "-Before", "-After", "-Batches", "-Fasta", "-FimoFile", "-Output",
                                     "-pval", "-MinShare", "-Shuffles", "-Seed", "-Threads", "-Metacluster1", "-Metacluster2",
                                     "-FusionBreakup", "-ZScoreOutput", "-MinChange"});
        const std::string beforeText = args.required("-Before"), afterText = args.required("-After");
        const double accepted = args.number("-pval", .05), minShare = args.number("-MinShare", .005);
        const int shuffles = args.number("-Shuffles", 200);
        if (shuffles < 0) throw Error("-Shuffles must be 0 or more");

        // The cells
        const auto names = readNames(args.required("-SampleList"));
        std::vector<std::string> batchTexts;
        if (args.has("-Batches"))
            for (const auto part : splitView(args.text("-Batches"), ',')) batchTexts.emplace_back(part);
        Cells cells;
        for (const auto& name : names) {
            const bool isBefore = name.find(beforeText) != std::string::npos, isAfter = name.find(afterText) != std::string::npos;
            if (isBefore && isAfter) throw Error("The cell " + name + " matches both -Before and -After");
            cells.group.push_back(char(isBefore ? 0 : isAfter ? 1 : -1));
            int batch = batchTexts.empty() ? 0 : -1;
            for (size_t b = 0; b < batchTexts.size(); ++b)
                if (name.find(batchTexts[b]) != std::string::npos) {
                    if (batch >= 0) throw Error("The cell " + name + " is in more than one of the -Batches");
                    batch = int(b);
                }
            if (batch < 0) throw Error("The cell " + name + " is in none of the -Batches");
            cells.batch.push_back(batch);
        }
        const auto countOf = [&](int group, int batch) {
            int n = 0;
            for (size_t c = 0; c < names.size(); ++c) n += cells.group[c] == group && (batch < 0 || cells.batch[c] == batch);
            return n;
        };
        if (countOf(0, -1) < 2 || countOf(1, -1) < 2) throw Error("There must be two or more cells with -Before and with -After in their names");

        // The regions
        const auto compositions = readCompositions(args.required("-Fasta"));
        std::vector<std::vector<int>> open;
        std::vector<double> depth(names.size());
        std::vector<double> gc, cpg, length, openness;
        IntervalIndex index;
        std::map<std::tuple<std::string, int, int>, size_t> regionIds;
        size_t withoutSequence = 0;
        {
            const std::string path = args.required("-Matrix");
            LineReader reader(path);
            for (std::string line; reader.next(line);) {
                if (line.empty()) continue;
                const auto fields = splitView(line, '\t');
                const std::string name(fields[0]);
                const size_t colon = name.rfind(':'), dash = name.rfind('-');
                if (colon == std::string::npos || dash == std::string::npos || dash < colon) throw Error(path + " has a line that doesn't start with a region such as chr1:100-300: " + name);
                if (fields.size() != names.size() + 1)
                    throw Error(path + " has " + std::to_string(fields.size() - 1) + " values for " + name + ", but -SampleList has " + std::to_string(names.size()) + " cells");
                std::vector<int> in;
                int used = 0;
                for (size_t c = 0; c < names.size(); ++c) {
                    const std::string value(fields[c + 1]);
                    char* end = nullptr;
                    const double number = std::strtod(value.c_str(), &end);
                    if (end == value.c_str()) throw Error(path + " has something that is not a number for " + name);
                    if (number > 0) {
                        in.push_back(int(c));
                        depth[c] += 1;
                        used += cells.group[c] >= 0;
                    }
                }
                const auto found = compositions.find(name);
                if (found == compositions.end() || !found->second.length) {
                    ++withoutSequence;
                    continue;
                }
                if (!used) continue;
                const std::string chrom = name.substr(0, colon);
                const int start = int(parseInteger(name.substr(colon + 1, dash - colon - 1), "a start in " + path));
                const int stop = int(parseInteger(name.substr(dash + 1), "a stop in " + path));
                if (!regionIds.try_emplace({chrom, start, stop}, open.size()).second) throw Error(path + " has " + name + " twice");
                index.add(chrom, start, stop, open.size());
                gc.push_back(found->second.gcShare());
                cpg.push_back(found->second.cpgShare());
                length.push_back(found->second.length);
                openness.push_back(used);
                open.push_back(std::move(in));
            }
        }
        index.build();
        const size_t regions = open.size();
        if (regions < 100) throw Error("Only " + std::to_string(regions) + " regions of -Matrix are in -Fasta. This needs 100 or more");
        if (withoutSequence) std::cerr << "Warning: " << withoutSequence << " regions have no sequence in -Fasta and are left out\n";

        // The motifs
        std::map<std::string, std::vector<Site>> sites;
        {
            const std::string path = args.required("-FimoFile");
            LineReader reader(path);
            std::string line;
            reader.next(line);
            const auto titles = splitView(line, '\t');
            size_t sequence = 2;
            for (size_t i = 0; i < titles.size(); ++i)
                if (titles[i] == "sequence_name" || titles[i] == "sequence name") sequence = i;
            std::set<std::tuple<std::string, std::string, int, int, char>> seen;
            while (reader.next(line)) {
                if (line.empty() || line[0] == '#') continue;
                const auto fields = splitView(line, '\t');
                if (fields.size() < sequence + 7) continue;
                const std::string motif(fields[0]), chrom(fields[sequence]);
                const int start = int(parseInteger(fields[sequence + 1], "a start in " + path));
                const int stop = int(parseInteger(fields[sequence + 2], "a stop in " + path));
                const char strand = fields[sequence + 3].empty() ? '.' : fields[sequence + 3][0];
                if (!seen.emplace(motif, chrom, start, stop, strand).second) continue;
                index.overlaps(chrom, start, stop, [&](size_t region, int from, int to) {
                    if (from <= start && stop <= to) sites[motif].push_back({region, start, stop, strand});
                });
            }
        }
        std::vector<std::string> motifs;
        std::vector<std::vector<size_t>> hits;
        for (const auto& [motif, list] : sites) {
            std::vector<size_t> in;
            for (const Site& site : list) in.push_back(site.region);
            std::sort(in.begin(), in.end());
            in.erase(std::unique(in.begin(), in.end()), in.end());
            if (double(in.size()) < minShare * double(regions) || in.size() == regions) continue;
            motifs.push_back(motif);
            hits.push_back(std::move(in));
        }
        if (motifs.empty()) throw Error("No motif has a match in enough regions. Check -FimoFile");

        // What else could explain a difference
        const int bins = int(std::clamp<size_t>(regions / 100, 1, 10));
        Adjustment adjustment(regions);
        for (const auto* values : {&gc, &cpg, &length, &openness}) adjustment.addBins(*values, bins);
        const int threads = args.threads();
        std::vector<double> size(motifs.size());  // of each motif's column after the adjustment
        parallelFor(motifs.size(), threads, [&](size_t m) {
            std::vector<double> column(regions);
            for (const size_t r : hits[m]) column[r] = 1;
            adjustment.remove(column);
            size[m] = std::sqrt(dot(column, column));
        });

        // The t value of each motif in a linear model with all of the above
        const auto test = [&](std::vector<double> y) {
            adjustment.remove(y);
            const double scale = std::sqrt(dot(y, y));
            std::vector<double> t(motifs.size());
            for (size_t m = 0; m < motifs.size(); ++m) {
                if (size[m] < 1e-6 || scale <= 0) continue;
                double sum = 0;
                for (const size_t r : hits[m]) sum += y[r];
                const double r = std::clamp(sum / (size[m] * scale), -1 + 1e-12, 1 - 1e-12);
                t[m] = r * std::sqrt(adjustment.freedom() / (1 - r * r));
            }
            return t;
        };
        const auto changes = change(open, depth, cells.group);
        const auto t = test(changes);

        // Shuffling the cells within each replicate shows how far the t values
        // spread by chance. Regions are not independent, so that can be more
        // than theory says.
        std::vector<std::vector<double>> byChance(static_cast<size_t>(shuffles));
        const unsigned seed = args.number("-Seed", 1u);
        parallelFor(byChance.size(), threads, [&](size_t s) {
            std::seed_seq seeds{seed, unsigned(s)};
            std::mt19937 random(seeds);
            auto group = cells.group;
            for (int b = 0; b < std::max(1, int(batchTexts.size())); ++b) {
                std::vector<size_t> in;
                for (size_t c = 0; c < group.size(); ++c)
                    if (cells.batch[c] == b && group[c] >= 0) in.push_back(c);
                for (size_t i = in.size(); i > 1; --i) std::swap(group[in[i - 1]], group[in[random() % i]]);
            }
            byChance[s] = test(change(open, depth, group));
        });
        std::vector<double> spread(motifs.size(), 1.0);
        for (size_t m = 0; m < motifs.size() && shuffles > 0; ++m) {
            double squares = 0;
            for (const auto& values : byChance) squares += values[m] * values[m];
            spread[m] = std::max(1.0, std::sqrt(squares / shuffles));
        }
        const auto ratesOf = [&](const std::vector<double>& values) {
            std::vector<double> p(values.size());
            for (size_t m = 0; m < p.size(); ++m) p[m] = p2(values[m] / spread[m]);
            return falseDiscoveryRates(p);
        };
        const auto rates = ratesOf(t);
        int falseAlarms = 0;
        for (const auto& values : byChance) {
            const auto chanceRates = ratesOf(values);
            falseAlarms += std::any_of(chanceRates.begin(), chanceRates.end(), [&](double rate) { return rate <= accepted; });
        }

        // The same per replicate, to see if they agree
        std::vector<std::vector<double>> perBatch;
        std::string batchTitles;
        for (int b = 0; b < int(batchTexts.size()); ++b) {
            if (countOf(0, b) < 2 || countOf(1, b) < 2) continue;
            auto group = cells.group;
            for (size_t c = 0; c < group.size(); ++c)
                if (cells.batch[c] != b) group[c] = -1;
            perBatch.push_back(test(change(open, depth, group)));
            batchTitles += "\tt_" + batchTexts[size_t(b)];
        }

        std::vector<size_t> order(motifs.size());
        for (size_t m = 0; m < order.size(); ++m) order[m] = m;
        std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return p2(t[a] / spread[a]) < p2(t[b] / spread[b]); });
        auto table = openForWriting(args.required("-Output"));
        table << "motif\tregions\tshare\tdirection\tt\tspread_by_chance\tp\tfalse_discovery_rate" << batchTitles << '\n';
        size_t opening = 0, closing = 0;
        for (const size_t m : order) {
            table << motifs[m] << '\t' << hits[m].size() << '\t' << text(double(hits[m].size()) / double(regions)) << '\t'
                  << (t[m] > 0 ? "opening" : "closing") << '\t' << text(t[m]) << '\t' << text(spread[m]) << '\t'
                  << text(p2(t[m] / spread[m])) << '\t' << text(rates[m]);
            for (const auto& values : perBatch) table << '\t' << text(values[m]);
            table << '\n';
            if (rates[m] <= accepted) ++(t[m] > 0 ? opening : closing);
        }
        std::cout << motifs.size() << " motifs in " << regions << " regions, " << countOf(0, -1) << " cells before and " << countOf(1, -1) << " after\n"
                  << opening << " more common in opening and " << closing << " in closing regions, at a false discovery rate of " << text(accepted) << '\n';
        if (shuffles) std::cout << falseAlarms << " of " << shuffles << " shuffles had any such motif\n";

        if (!args.has("-ZScoreOutput")) return;
        const int count1 = args.requiredPositive("-Metacluster1"), count2 = args.requiredPositive("-Metacluster2");
        const std::string combos = comboPrefix(args.required("-FusionBreakup"));
        const double minChange = args.number("-MinChange", 1.645);
        std::vector<std::vector<std::pair<size_t, std::string>>> perPair;  // region and name
        for (int i = 0; i < count1; ++i)
            for (int j = 0; j < count2; ++j) {
                std::map<size_t, std::string> found;
                for (const Link& link : readCombo(combos, i, j))
                    if (const auto region = regionIds.find({link.chrom, link.start, link.stop}); region != regionIds.end())
                        found[region->second] = link.chrom;
                perPair.emplace_back(found.begin(), found.end());
            }
        auto enriched = openForWriting(args.required("-ZScoreOutput"));
        size_t lines = 0;
        for (const size_t m : order) {
            if (rates[m] > accepted) continue;
            std::unordered_map<size_t, std::vector<const Site*>> inRegion;
            for (const Site& site : sites.at(motifs[m]))
                if (changes[site.region] * (t[m] > 0 ? 1 : -1) >= minChange) inRegion[site.region].push_back(&site);
            for (size_t p = 0; p < perPair.size(); ++p) {
                std::string list;
                int matched = 0;
                for (const auto& [region, chrom] : perPair[p]) {
                    const auto here = inRegion.find(region);
                    if (here == inRegion.end()) continue;
                    ++matched;
                    for (const Site* site : here->second)
                        list += '\t' + chrom + ':' + std::to_string(site->start) + '-' + std::to_string(site->stop) + '-' + site->strand;
                }
                if (!matched) continue;
                enriched << motifs[m] << '\t' << p / size_t(count2) << '\t' << p % size_t(count2) << '\t'
                         << text(matched / double(perPair[p].size())) << '\t' << text(rates[m]) << list << '\n';
                ++lines;
            }
        }
        if (!lines) std::cerr << "Warning: no enriched motif has a site in a linked region that changes\n";
    });
}

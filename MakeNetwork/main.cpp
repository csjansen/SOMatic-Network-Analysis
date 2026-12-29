// Turns enriched motifs (or ChIP peaks) into a list of TF -> gene links.
// Copyright (C) 2020 Camden Sinclair Jansen.

#include <cctype>
#include <iostream>
#include <unordered_map>

#include "args.hpp"
#include "regions.hpp"

using namespace somatic;

namespace {

const char* const usage =
    "Usage: MakeNetwork -Metacluster1 <n> -Metacluster2 <n> -FusionBreakup <folder> -ZScoreFile <file>\n"
    "                   -Output <file> [options]\n"
    "  -Metacluster1   number of metaclusters in SOM 1\n"
    "  -Metacluster2   number of metaclusters in SOM 2\n"
    "  -FusionBreakup  folder with the Combo_ files from SOMatic's Link script\n"
    "  -ZScoreFile     the -ZScoreOutput file of MotifZScore\n"
    "Options:\n"
    "  -MotifFile      table (HOCOMOCO tsv) with the motif ID in the first column and a \"Transcription factor\"\n"
    "                  column <third column if none has that name; motif IDs are used without a table>\n"
    "  -AllGenes       link a binding site to every gene of its region <only the first gene listed>\n"
    "  -XenoGene       table with a gene in the first column and the name to use instead in the third\n"
    "  -ChIP           -ZScoreFile is a BED file of ChIP peaks and -MotifFile the name of the sample\n";

using Names = std::unordered_map<std::string, std::string>;

const std::string& nameOf(const Names& names, const std::string& id) {
    const auto found = names.find(id);
    return found == names.end() || found->second.empty() ? id : found->second;
}

Names readMotifNames(const std::string& path) {
    Names names;
    LineReader reader(path);
    std::string line;
    if (!reader.next(line)) return names;
    size_t column = 2;
    const auto header = splitView(line, '\t');
    for (size_t i = 0; i < header.size(); ++i)
        if (header[i] == "Transcription factor") column = i;
    while (reader.next(line)) {
        const auto fields = splitView(line, '\t');
        if (fields.size() > column) names[std::string(fields[0])] = fields[column];
    }
    return names;
}

Names readXenoGenes(const std::string& path) {
    Names names;
    LineReader reader(path);
    for (std::string line; reader.next(line);) {
        auto fields = split(line, '\t');
        if (fields.size() < 3) continue;
        for (char& c : fields[2]) c = char(std::toupper(static_cast<unsigned char>(c)));
        names[fields[0]] = fields[2];
    }
    return names;
}

// "chr1:100-120-+". The name of a contig may hold ':' and '-' itself.
bool parseSite(const std::string& text, Link& site, char& strand) {
    const size_t colon = text.rfind(':');
    if (colon == std::string::npos) return false;
    const size_t dash = text.find('-', colon), last = text.find('-', dash + 1);
    if (dash == std::string::npos || last == std::string::npos || last + 1 >= text.size()) return false;
    const std::string_view view = text;
    site.chrom = text.substr(0, colon);
    site.start = int(parseInteger(view.substr(colon + 1, dash - colon - 1), "the start of " + text));
    site.stop = int(parseInteger(view.substr(dash + 1, last - dash - 1), "the stop of " + text));
    strand = text[last + 1];
    return true;
}

}  // namespace

int main(int argc, char** argv) {
    return runTool(argc, usage, [&] {
        const Args args(argc, argv, {"-Metacluster1", "-Metacluster2", "-FusionBreakup", "-ZScoreFile", "-MotifFile",
                                     "-Output", "-XenoGene"}, {"-ChIP", "-AllGenes"});
        const int count1 = args.requiredPositive("-Metacluster1"), count2 = args.requiredPositive("-Metacluster2");
        const bool chip = args.has("-ChIP"), allGenes = args.has("-AllGenes");
        const std::string combos = comboPrefix(args.required("-FusionBreakup"));

        Names xenoGenes, motifNames;
        if (args.has("-XenoGene")) xenoGenes = readXenoGenes(args.required("-XenoGene"));
        if (!chip && args.has("-MotifFile")) motifNames = readMotifNames(args.required("-MotifFile"));

        // All links in one list, by pair and then in the order of the file.
        // Each pair has an index of its own; ChIP peaks may fall in any pair.
        struct PairLink : Link { int i, j; };
        std::vector<PairLink> links;
        std::vector<IntervalIndex> indexes(chip ? 1 : size_t(count1) * count2);
        for (int i = 0; i < count1; ++i)
            for (int j = 0; j < count2; ++j)
                for (Link& link : readCombo(combos, i, j)) {
                    indexes[chip ? 0 : size_t(i) * count2 + j].add(link.chrom, link.start, link.stop, links.size());
                    link.gene = nameOf(xenoGenes, link.gene);
                    links.push_back({std::move(link), i, j});
                }
        if (links.empty()) throw Error("No linked regions in " + combos + "0_0 and the files after it. Check -FusionBreakup");
        for (auto& index : indexes) index.build();

        LineReader input(args.required("-ZScoreFile"));
        auto output = openForWriting(args.required("-Output"));
        size_t written = 0;
        for (std::string line; input.next(line);) {
            const auto fields = split(line, '\t');
            if (fields.size() < 6) continue;

            if (chip) {
                const int start = int(parseInteger(fields[1], "a peak's start")), stop = int(parseInteger(fields[2], "a peak's stop"));
                size_t first = links.size();
                indexes[0].overlaps(fields[0], start, stop, [&](size_t id, int from, int to) {
                    const double covered = (std::min(to, stop) - std::max(from, start)) / double(stop - start);
                    if (covered > .5) first = std::min(first, id);
                });
                if (first == links.size()) continue;
                const PairLink& link = links[first];
                output << args.text("-MotifFile") << "\t->\t" << link.gene << '\t' << link.chrom << '\t' << start << '\t'
                       << stop << '\t' << link.i << '\t' << link.j << "\t\n";
                ++written;
                continue;
            }

            const auto i = parseInteger(fields[1], "a metacluster"), j = parseInteger(fields[2], "a metacluster");
            if (i < 0 || i >= count1 || j < 0 || j >= count2)
                throw Error("-ZScoreFile has metaclusters outside -Metacluster1 and -Metacluster2");
            const std::string& name = nameOf(motifNames, fields[0]);
            std::vector<size_t> ids;
            for (size_t f = 5; f < fields.size(); ++f) {
                Link site;
                char strand;
                if (!parseSite(fields[f], site, strand)) continue;
                ids.clear();
                indexes[i * count2 + j].overlaps(site.chrom, site.start, site.stop, [&](size_t id, int, int) { ids.push_back(id); });
                std::sort(ids.begin(), ids.end());
                for (size_t k = 0; k < ids.size() && (k == 0 || allGenes); ++k) {
                    const std::string& gene = links[ids[k]].gene;
                    if (std::any_of(ids.begin(), ids.begin() + k, [&](size_t id) { return links[id].gene == gene; })) continue;
                    output << fields[0] << '\t' << name << "\t->\t" << gene << '\t' << site.chrom << '\t' << site.start << '\t'
                           << site.stop << '\t' << strand << '\t' << fields[1] << '\t' << fields[2] << '\t' << fields[3] << '\t'
                           << fields[4] << '\n';
                    ++written;
                }
            }
        }
        std::cout << "Wrote " << written << " links" << std::endl;
    });
}

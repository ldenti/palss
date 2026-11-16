#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <string_view>
#include <vector>

#include "gbwtgraph/gbz.h"

int main(int argc, char *argv[]) {
  if (argc < 3) {
    std::cerr << "Usage: " << argv[0] << " <gbz_file> <samples_file>"
              << std::endl;
    return 1;
  }

  std::string gbz_fn = argv[1];
  std::string samples_fn = argv[2];

  std::vector<std::string> samples;
  std::ifstream file(samples_fn);
  if (!file) {
    std::cerr << "Cannot open " << samples_fn << std::endl;
    return 1;
  }
  std::string line;
  while (std::getline(file, line)) {
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
    if (!line.empty())
      samples.push_back(line);
  }
  file.close();

  gbwtgraph::GBZ gbz;
  sdsl::simple_sds::load_from(gbz, gbz_fn);

  const gbwt::Metadata &metadata = gbz.index.metadata;
  if (!metadata.hasPathNames() || !metadata.hasSampleNames()) {
    std::cerr << "The GBZ has no path/sample names" << std::endl;
    return 1;
  }

  // Drop unknown samples (metadata.sample returns an out-of-range id) and
  // duplicates, otherwise paths would be missed or printed twice
  {
    std::vector<std::string> valid;
    std::set<std::string> seen;
    for (const std::string &sample : samples) {
      if (metadata.sample(sample) >= metadata.samples()) {
        std::cerr << "Warning: sample " << sample << " not found in GBZ"
                  << std::endl;
        continue;
      }
      if (seen.insert(sample).second)
        valid.push_back(sample);
    }
    samples = valid;
  }

  std::map<gbwt::size_type, size_t> path_lengths;

  std::set<gbwt::node_type> nodes;
  std::set<gbwt::edge_type> edges;

  for (const std::string &sample : samples) {
    gbwt::size_type sample_id = metadata.sample(sample);
    std::vector<gbwt::size_type> paths = metadata.pathsForSample(sample_id);
    for (size_t pp = 0; pp < paths.size(); ++pp) {
      gbwt::size_type path_id = paths[pp];
      gbwt::size_type seq_id = gbwt::Path::encode(path_id, false);

      size_t l = 0;
      gbwt::edge_type curr = gbz.index.start(seq_id);
      // Empty paths start at the endmarker: no node must be accessed
      gbwt::node_type last = gbwt::ENDMARKER;
      while (curr.first != gbwt::ENDMARKER) {
        nodes.insert(curr.first);
        l += gbz.graph.get_length(
            gbwtgraph::GBWTGraph::node_to_handle(curr.first));
        if (last != gbwt::ENDMARKER)
          edges.insert(std::make_pair(last, curr.first));
        last = curr.first;
        curr = gbz.index.LF(curr);
      }
      path_lengths[path_id] = l;
    }
  }

  std::cerr << "Extracting " << path_lengths.size() << " paths" << std::endl;

  std::cout << "H\tVN:Z:1.1" << std::endl;

  // XXX: this could be done way better (no need to store strings): pieces of a
  // segment have consecutive node ids, so segments could be streamed in order

  // Print S lines (one per original segment, pieces joined in forward
  // orientation)
  std::map<std::string, std::map<size_t, std::string>> segments;
  for (const auto &node : nodes) {
    gbwtgraph::handle_t handle = gbz.graph.node_to_handle(node);
    if (gbz.graph.get_is_reverse(handle))
      handle = gbz.graph.flip(handle);
    auto name_offset = gbz.graph.get_segment_name_and_offset(handle);
    std::string_view v = gbz.graph.get_sequence_view(handle);
    segments[name_offset.first][name_offset.second] =
        std::string(v.data(), v.size());
  }
  for (const auto &segment : segments) {
    std::cout << "S\t" << segment.first << "\t";
    for (const auto &piece : segment.second)
      std::cout << piece.second;
    std::cout << std::endl;
  }

  // Print L lines
  // XXX: links are deduplicated via strings; edges are already unique, so this
  // set could be dropped or keyed on (name, orientation) tuples
  std::set<std::string> links;
  for (const auto &edge : edges) {
    gbwt::node_type from = edge.first;
    gbwt::node_type to = edge.second;
    std::string from_gfa_name =
        gbz.graph.get_segment_name(gbz.graph.node_to_handle(from));
    std::string to_gfa_name =
        gbz.graph.get_segment_name(gbz.graph.node_to_handle(to));

    // Skip edges between consecutive pieces of the same segment
    if (from_gfa_name == to_gfa_name &&
        gbz.graph.get_segment_offset(gbz.graph.node_to_handle(to)) != 0)
      continue;

    std::string line = "L\t" + from_gfa_name + "\t" +
                       (gbwt::Node::is_reverse(from) ? '-' : '+') + "\t" +
                       to_gfa_name + "\t" +
                       (gbwt::Node::is_reverse(to) ? '-' : '+') + "\t" + "0M";

    if (links.find(line) != links.end())
      continue;
    std::cout << line << std::endl;
    links.insert(line);
  }

  // Print W lines
  // XXX: each path is walked twice (here and above); the walk could be stored
  for (const std::string &sample : samples) {
    gbwt::size_type sample_id = metadata.sample(sample);
    std::vector<gbwt::size_type> paths = metadata.pathsForSample(sample_id);
    for (size_t pp = 0; pp < paths.size(); ++pp) {
      gbwt::size_type path_id = paths[pp];

      gbwt::FullPathName fpn = metadata.fullPath(path_id);

      std::cout << "W"
                << "\t" << fpn.sample_name << "\t";
      size_t haplotype =
          (fpn.haplotype == gbwtgraph::GBWTGraph::NO_PHASE ? 0 : fpn.haplotype);
      std::cout << haplotype << "\t" << fpn.contig_name << "\t" << fpn.offset
                << "\t" << fpn.offset + path_lengths[path_id] << "\t";

      gbwt::size_type seq_id = gbwt::Path::encode(path_id, false);
      gbwt::edge_type curr = gbz.index.start(seq_id);
      while (curr.first != gbwt::ENDMARKER) {
        gbwtgraph::handle_t h = gbz.graph.node_to_handle(curr.first);
        // Print each segment once, at its first piece in path orientation
        if (gbz.graph.get_segment_offset(h) == 0)
          std::cout << (gbwt::Node::is_reverse(curr.first) ? '<' : '>')
                    << gbz.graph.get_segment_name(h);
        curr = gbz.index.LF(curr);
      }
      std::cout << std::endl;
    }
  }

  return 0;
}

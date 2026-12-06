#include "mycorrhiza.h"
#include <map>
#include <numeric>

namespace endr {
namespace {
Indices axis_indices(SEXP x, int count, int limit) {
    Indices result = Rcpp::as<Indices>(x);
    if (static_cast<int>(result.size()) != count) Rcpp::stop("Invalid mycorrhizal axis length.");
    for (int& i : result) {
        if (i < 1 || i > limit) Rcpp::stop("Invalid mycorrhizal coordinate.");
        --i;
    }
    return result;
}

Vec parameter(const Rcpp::List& m, const char* key, int size) {
    Vec v = Rcpp::as<Vec>(m[key]);
    if (v.size() != size || !v.allFinite()) Rcpp::stop("Invalid native parameter '%s'.", key);
    return v;
}

template<class T> std::size_t bytes(const std::vector<T>& v) { return v.capacity() * sizeof(T); }
}

MycoPlan::MycoPlan(const Rcpp::List& m, int nplants, int nfungi, int nstocks, double byte_limit,
                   const std::string& request)
    : plants(nplants), fungi(nfungi), actors(nplants + nfungi), classes(Rf_length(m["classes"])),
      stocks(nstocks), host(axis_indices(m["host"], fungi, plants)),
      stock_class(axis_indices(m["stock_class"], stocks, classes)), owner(actors),
      cap(parameter(m, "host_supply", plants)), fungal_growth(parameter(m, "fungal_growth", fungi)),
      yield(parameter(m, "fungal_yield", fungi)), loss(parameter(m, "fungal_loss", fungi)), layout(request) {
    std::iota(owner.begin(), owner.begin() + plants, 0);
    std::copy(host.begin(), host.end(), owner.begin() + plants);
    if (m.containsElementNamed("selectivity")) {
        Rcpp::List s = m["selectivity"];
        strength = parameter(s, "strength", plants);
        threshold = parameter(s, "min_benefit", plants);
        selective = fungi && (strength.array() > 0).any();
        if (selective) {
            partners.resize(plants);
            for (int f = 0; f < fungi; ++f) partners[host[f]].push_back(f);
        }
    }
    std::vector<AccessRow> rows(actors);
    std::size_t nnz = 0;
    auto collect = [&](SEXP input, int offset, int count) {
        const auto matrix = Rcpp::as<Eigen::Map<CSC>>(input);
        if (matrix.rows() != count || matrix.cols() != stocks) Rcpp::stop("Invalid access dimensions.");
        nnz += matrix.nonZeros();
        if (nnz > std::numeric_limits<int>::max()) Rcpp::stop("Too many access routes.");
        for (int j = 0; j < stocks; ++j) {
            for (Eigen::Map<CSC>::InnerIterator e(matrix, j); e; ++e)
                rows[offset + e.row()].emplace_back(j, e.value());
        }
    };
    collect(m["root_access"], 0, plants);
    collect(m["fungal_access"], plants, fungi);
    double cells = static_cast<double>(actors) * stocks;
    occupancy = cells ? nnz / cells : 0;
    if (layout == "auto" && actors <= 8 && stocks <= 6) layout = "routes";
    Indices representatives;
    if (layout == "profiles" || (layout == "auto" && actors >= 32)) {
        std::map<AccessRow, int> ids;
        profile.resize(actors);
        for (int i = 0; i < actors; ++i) {
            auto item = ids.emplace(rows[i], static_cast<int>(ids.size()));
            if (item.second) representatives.push_back(i);
            profile[i] = item.first->second;
            // Stop looking for heavy sharing once even identical remaining rows cannot qualify.
            if (layout == "auto" && representatives.size() > static_cast<std::size_t>(actors / 8)) break;
        }
        if (layout == "auto" && representatives.size() <= static_cast<std::size_t>(actors / 8))
            layout = "profiles";
        if (layout != "profiles") Indices().swap(profile);
    }
    if (layout == "auto") layout = occupancy >= 0.19 ? "dense" : "sparse";
    if (layout == "dense" || layout == "sparse") {
        try {
            if (layout == "dense" && (cells > std::numeric_limits<Eigen::Index>::max() / sizeof(double) ||
                cells * sizeof(double) > byte_limit)) throw std::bad_alloc();
            prepare_blocks(rows);
        } catch (const std::bad_alloc&) {
            if (layout != "dense") throw;
            std::vector<AccessBlock>().swap(blocks);
            fallback = true;
            layout = "sparse";
            prepare_blocks(rows);
        }
    } else {
        if (layout == "routes") {
            representatives.resize(actors);
            std::iota(representatives.begin(), representatives.end(), 0);
            profile = representatives;
        } else if (layout != "profiles") Rcpp::stop("Unknown mycorrhizal access layout.");
        pack(rows, representatives);
    }
}

void MycoPlan::prepare_blocks(const std::vector<AccessRow>& rows) {
    blocks.resize(classes);
    Indices local(stocks);
    for (int j = 0; j < stocks; ++j) {
        auto& members = blocks[stock_class[j]].stocks;
        local[j] = members.size();
        members.push_back(j);
    }
    std::vector<std::vector<Eigen::Triplet<double>>> entries(classes);
    if (layout == "dense")
        for (auto& block : blocks) block.dense = Mat::Zero(actors, block.stocks.size());
    for (int a = 0; a < actors; ++a) {
        for (const auto& entry : rows[a]) {
            int j = entry.first, k = stock_class[j];
            if (layout == "dense") blocks[k].dense(a, local[j]) = entry.second;
            else entries[k].emplace_back(a, local[j], entry.second);
        }
    }
    if (layout == "sparse") {
        for (int k = 0; k < classes; ++k) {
            auto& matrix = blocks[k].sparse;
            matrix.resize(actors, blocks[k].stocks.size());
            matrix.setFromTriplets(entries[k].begin(), entries[k].end());
            matrix.makeCompressed();
        }
    }
}

void MycoPlan::pack(const std::vector<AccessRow>& rows, const Indices& representatives) {
    for (int a : representatives) {
        AccessRow row = rows[a];
        std::stable_sort(row.begin(), row.end(), [&](const auto& x, const auto& y) {
            return stock_class[x.first] < stock_class[y.first];
        });
        begin_row.push_back(groups.size());
        int previous = -1;
        for (const auto& entry : row) {
            int k = stock_class[entry.first];
            if (k != previous) {
                previous = k;
                int start = source.size();
                groups.push_back({k, start, start});
            }
            source.push_back(entry.first);
            coefficient.push_back(entry.second);
            ++groups.back().end;
        }
    }
    begin_row.push_back(groups.size());
}

std::size_t MycoPlan::access_bytes() const {
    std::size_t size = bytes(blocks) + bytes(profile) + bytes(begin_row) + bytes(groups) +
                       bytes(source) + bytes(coefficient);
    for (const auto& b : blocks) {
        size += bytes(b.stocks) + sizeof(double) * b.dense.size();
        size += (sizeof(double) + sizeof(CSC::StorageIndex)) * b.sparse.data().allocatedSize();
        if (b.sparse.outerIndexPtr()) size += sizeof(CSC::StorageIndex) * (b.sparse.outerSize() + 1);
    }
    return size;
}

std::size_t MycoPlan::plan_bytes() const {
    std::size_t n = sizeof(*this) + access_bytes() + bytes(owner) + bytes(host) + bytes(stock_class) +
        bytes(partners) + sizeof(double) * (cap.size() + fungal_growth.size() + yield.size() +
                                           loss.size() + strength.size() + threshold.size());
    for (const auto& row : partners) n += bytes(row);
    return n;
}

double MycoPlan::scratch_bytes() const {
    double n = 2.0 * plants * classes + actors + 2.0 * plants + stocks + fungi;
    if (selective) n += static_cast<double>(actors) * classes + actors;
    if (layout == "profiles") n += groups.size();
    if (!blocks.empty()) n += actors + stocks;
    return sizeof(double) * n;
}
}

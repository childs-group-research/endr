// Developer probe compiled in a temporary directory by study.R.
// Include the package implementation so every candidate uses the same feeding arithmetic.
#include "native-plan.cpp"
#include "mycorrhiza.cpp"
#include "mycorrhiza-rates.cpp"
#include "grouped.cpp"
#include "rates.cpp"
#include <chrono>
#include <map>

namespace probe {
using endr::Indices;
using endr::Vec;
using endr::Mat;
using RowMatrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
using CSC = Eigen::SparseMatrix<double>;
using Row = std::vector<std::pair<int, double>>;
using Clock = std::chrono::steady_clock;

enum class Layout { routes, profiles, sparse, dense };

Layout layout_for(const std::string& name) {
    if (name == "routes") return Layout::routes;
    if (name == "profiles") return Layout::profiles;
    if (name == "sparse") return Layout::sparse;
    if (name == "dense") return Layout::dense;
    Rcpp::stop("Unknown access layout.");
}

template<class T> std::size_t bytes(const std::vector<T>& x) { return x.capacity() * sizeof(T); }

struct Group { int nutrient, first, end; };
struct Block { Mat dense; CSC sparse; };

struct Access {
    Layout kind;
    int actors, classes, stocks;
    Indices profile, begin_row, source;
    std::vector<Group> groups;
    std::vector<double> coefficient;
    std::vector<Block> block;
    std::vector<Indices> members;

    Access(const Rcpp::List& input, Layout layout, int n, int k, int j)
        : kind(layout), actors(n), classes(k), stocks(j) {
        const Indices cls = Rcpp::as<Indices>(input["class"]);
        const Indices who = Rcpp::as<Indices>(input["row"]);
        const Indices where = Rcpp::as<Indices>(input["col"]);
        const Vec val = Rcpp::as<Vec>(input["value"]);
        if (kind == Layout::sparse || kind == Layout::dense) {
            members.resize(k);
            block.resize(k);
            Indices local(j);
            for (int s = 0; s < j; ++s) {
                local[s] = members[cls[s]].size();
                members[cls[s]].push_back(s);
            }
            std::vector<endr::Entries> entries(k);
            for (int a = 0; a < k; ++a)
                if (kind == Layout::dense) block[a].dense = Mat::Zero(n, members[a].size());
            for (int e = 0; e < val.size(); ++e) {
                const int s = where[e], a = cls[s];
                if (kind == Layout::dense) block[a].dense(who[e], local[s]) = val[e];
                else entries[a].emplace_back(who[e], local[s], val[e]);
            }
            if (kind == Layout::sparse) for (int a = 0; a < k; ++a) {
                auto& m = block[a].sparse;
                m.resize(n, members[a].size());
                m.setFromTriplets(entries[a].begin(), entries[a].end());
                m.makeCompressed();
            }
            return;
        }

        // Canonicalise in class and then stock order once, independently of input order.
        std::vector<Row> rows(n);
        for (int e = 0; e < val.size(); ++e) rows[who[e]].emplace_back(where[e], val[e]);
        std::map<Row, int> keys;
        profile.resize(n);
        for (int a = 0; a < n; ++a) {
            auto& row = rows[a];
            std::sort(row.begin(), row.end(), [&](const auto& l, const auto& r) {
                return std::make_pair(cls[l.first], l.first) < std::make_pair(cls[r.first], r.first);
            });
            profile[a] = begin_row.size();
            if (kind == Layout::profiles) {
                auto item = keys.emplace(row, profile[a]);
                profile[a] = item.first->second;
                if (!item.second) continue;
            }
            begin_row.push_back(groups.size());
            int last = -1;
            for (const auto& entry : row) {
                int stock = entry.first;
                if (cls[stock] != last) {
                    last = cls[stock];
                    int start = source.size();
                    groups.push_back({last, start, start});
                }
                source.push_back(stock);
                coefficient.push_back(entry.second);
                ++groups.back().end;
            }
        }
        begin_row.push_back(groups.size());
    }

    std::size_t storage() const {
        std::size_t size = bytes(profile) + bytes(begin_row) + bytes(source) + bytes(groups) +
            bytes(coefficient) + bytes(block) + bytes(members);
        for (const auto& row : members) size += bytes(row);
        for (const auto& b : block) {
            size += sizeof(double) * b.dense.size();
            size += (sizeof(double) + sizeof(CSC::StorageIndex)) * b.sparse.data().allocatedSize();
            if (b.sparse.outerIndexPtr()) size += sizeof(CSC::StorageIndex) * (b.sparse.outerSize()+1);
        }
        return size;
    }

    double dot(const Group& g, const double* x) const {
        double sum = 0;
        for (int i = g.first; i < g.end; ++i) sum += coefficient[i] * x[source[i]];
        return sum;
    }
    void debit(const Group& g, double weight, Vec& uptake) const {
        for (int i = g.first; i < g.end; ++i) uptake[source[i]] += coefficient[i] * weight;
    }
};

struct Study {
    endr::Plan feeding;
    endr::Workspace food_work;
    Indices live, owner;
    int species, plants, fungi, stocks, classes, actors;
    bool skip_feeding, selective;
    RowMatrix half, content;
    Vec rate, cap, demand_rate, yield, loss, strength, threshold, turnover, supply;
    Access access;
    // Per-run buffers are sized before timing. Selective hosts also need root-only access.
    std::vector<Indices> partners;
    RowMatrix available, scale, partner, root_only;
    Vec biomass_factor, production, limitation, uptake, demand, score, best, total;
    Vec profiles_work, actor_work, stock_work;
    int calls = 0;

    Study(const Rcpp::List& food, const Rcpp::List& v, const std::string& kind, const std::string& feed)
        : feeding(food, R_NilValue, Rcpp::List::create(), feed == "skip" ? "grouped" : feed, 0),
          food_work(feeding.species), live(feeding.species, 1), owner(Rcpp::as<Indices>(v["owner"])),
          species(feeding.species), plants(feeding.producers.size()), fungi(owner.size()-plants),
          stocks(Rf_length(v["class"])), classes(Rcpp::as<int>(v["classes"])), actors(owner.size()),
          skip_feeding(feed == "skip"), selective(Rcpp::as<bool>(v["selective"])),
          half(Rcpp::as<Mat>(v["half"])), content(Rcpp::as<Mat>(v["content"])),
          rate(Rcpp::as<Vec>(v["growth"])), cap(Rcpp::as<Vec>(v["cap"])),
          demand_rate(Rcpp::as<Vec>(v["demand_rate"])), yield(Rcpp::as<Vec>(v["yield"])),
          loss(Rcpp::as<Vec>(v["loss"])), strength(Rcpp::as<Vec>(v["strength"])),
          threshold(Rcpp::as<Vec>(v["threshold"])), turnover(Rcpp::as<Vec>(v["turnover"])),
          supply(Rcpp::as<Vec>(v["supply"])), access(v, layout_for(kind), actors, classes, stocks),
          partners(selective ? plants : 0), available(plants,classes), scale(plants,classes),
          partner(selective ? fungi : 0, classes), root_only(selective ? plants : 0, classes),
          biomass_factor(actors), production(plants), limitation(plants), uptake(stocks),
          demand(fungi), score(selective ? fungi : 0), best(selective ? plants : 0), total(plants),
          profiles_work(access.kind == Layout::profiles ? access.groups.size() : 0),
          actor_work(access.block.empty() ? 0 : actors), stock_work(access.block.empty() ? 0 : stocks) {
        if (skip_feeding && !feeding.consumers.empty()) Rcpp::stop("Can skip only an empty feeding web.");
        if (selective) for (int f = 0; f < fungi; ++f) partners[owner[plants+f]].push_back(f);
        biomass_factor.head(plants).setOnes();
    }
    int states() const { return species + stocks + fungi; }

    void add_availability(int a, int k, double value) {
        double contribution = biomass_factor[a] * value;
        available(owner[a],k) += contribution;
        if (selective) {
            if (a >= plants) partner(a-plants,k) = contribution;
            else root_only(a,k) = contribution;
        }
    }
    void forward(const double* stock) {
        available.setZero();
        if (selective) { partner.setZero(); root_only.setZero(); }
        if (!access.block.empty()) {
            for (int k = 0; k < classes; ++k) {
                const auto& cols = access.members[k];
                auto local = stock_work.head(cols.size());
                for (std::size_t j = 0; j < cols.size(); ++j) local[j] = stock[cols[j]];
                if (access.kind == Layout::dense) actor_work.noalias() = access.block[k].dense * local;
                else actor_work.noalias() = access.block[k].sparse * local;
                for (int a = 0; a < actors; ++a) add_availability(a, k, actor_work[a]);
            }
        } else {
            if (access.kind == Layout::profiles)
                for (std::size_t g = 0; g < access.groups.size(); ++g)
                    profiles_work[g] = access.dot(access.groups[g],stock);
            for (int a = 0; a < actors; ++a) {
                int row = access.profile[a];
                for (int g = access.begin_row[row]; g < access.begin_row[row+1]; ++g) {
                    const auto& group = access.groups[g];
                    double value = access.kind == Layout::profiles ? profiles_work[g] : access.dot(group,stock);
                    add_availability(a,group.nutrient,value);
                }
            }
        }
    }
    void reverse() {
        uptake.setZero();
        if (!access.block.empty()) {
            for (int k = 0; k < classes; ++k) {
                for (int a = 0; a < actors; ++a) actor_work[a] = scale(owner[a],k) * biomass_factor[a];
                const auto& cols = access.members[k];
                auto local = stock_work.head(cols.size());
                if (access.kind == Layout::dense) local.noalias() = access.block[k].dense.transpose() * actor_work;
                else local.noalias() = access.block[k].sparse.transpose() * actor_work;
                for (std::size_t j = 0; j < cols.size(); ++j) uptake[cols[j]] = local[j];
            }
        } else {
            if (access.kind == Layout::profiles) profiles_work.setZero();
            for (int a = 0; a < actors; ++a) {
                int row = access.profile[a];
                for (int g = access.begin_row[row]; g < access.begin_row[row+1]; ++g) {
                    const auto& group = access.groups[g];
                    double w = scale(owner[a],group.nutrient) * biomass_factor[a];
                    if (access.kind == Layout::profiles) profiles_work[g] += w;
                    else access.debit(group,w,uptake);
                }
            }
            if (access.kind == Layout::profiles)
                for (std::size_t g = 0; g < access.groups.size(); ++g)
                    access.debit(access.groups[g],profiles_work[g],uptake);
        }
    }

    void transfers(const double* m, double* dy) {
        if (selective) best = threshold;
        total.setZero();
        for (int f = 0; f < fungi; ++f) {
            int h = owner[plants+f];
            demand[f] = demand_rate[f] * m[f];
            if (selective && strength[h] > 0 && demand[f] > 0) {
                double residual_limit = limitation[h];
                for (int k = 0; k < classes; ++k) {
                    if (half(h,k) == 0 || partner(f,k) == 0) continue;
                    double remaining = available(h,k) - partner(f,k);
                    if (partner(f,k) > 0.5*available(h,k)) {
                        // At most one positive contributor exceeds half of this total.
                        // Direct summation preserves the small routes hidden by subtraction.
                        remaining = root_only(h,k);
                        for (int g : partners[h]) if (g != f) remaining += partner(g,k);
                    }
                    residual_limit = std::min(residual_limit, remaining/(half(h,k)+remaining));
                }
                score[f] = limitation[h] - residual_limit;
                best[h] = std::max(best[h],score[f]);
            }
        }
        for (int f = 0; f < fungi; ++f) {
            int h = owner[plants+f];
            if (strength[h] > 0 && demand[f] > 0) {
                if (strength[h] == 1) demand[f] *= (score[f] == best[h]);
                else demand[f] *= std::exp(-strength[h]/(1-strength[h]) * (best[h]-score[f]));
            }
            total[h] += demand[f];
        }
        for (int h = 0; h < plants; ++h) {
            int i = feeding.producers[h];
            total[h] = total[h] > 0 ? std::min(1.0, cap[h]*food_work.biomass[i]/total[h]) : 0;
        }
        for (int f = 0; f < fungi; ++f) {
            int h = owner[plants+f];
            double payment = demand[f]*total[h];
            dy[feeding.producers[h]] -= payment;
            dy[species+stocks+f] = yield[f]*payment - loss[f]*m[f];
        }
    }
    void evaluate(const double* y, double* dy, bool food_only = false) {
        for (int i = 0; i < species; ++i) food_work.biomass[i] = live[i] ? y[i] : 0;
        if (!skip_feeding) endr::feeding_flux(feeding,live,food_work);
        for (int i = 0; i < species; ++i) {
            double net = skip_feeding ? 0 : food_work.gain[i] - food_work.loss[i];
            dy[i] = live[i] ? net - (feeding.mortality[i]+feeding.metabolism[i])*food_work.biomass[i] : 0;
        }
        if (food_only) return;
        const double* x = y+species;
        const double* m = x+stocks;
        biomass_factor.tail(fungi) = Eigen::Map<const Vec>(m,fungi);
        forward(x);
        for (int h = 0; h < plants; ++h) {
            int i = feeding.producers[h];
            double minimum = 1;
            for (int k = 0; k < classes; ++k)
                if (half(h,k) > 0) {
                    double e = available(h,k);
                    minimum = std::min(minimum, e/(e+half(h,k)));
                }
            limitation[h] = minimum;
            production[h] = rate[h]*food_work.biomass[i]*minimum;
            for (int k = 0; k < classes; ++k)
                scale(h,k) = available(h,k) > 0 ? content(h,k)*production[h]/available(h,k) : 0;
            dy[i] += production[h];
        }
        reverse();
        for (int j = 0; j < stocks; ++j)
            dy[species+j] = turnover[j]*(supply[j]-x[j])-x[j]*uptake[j];
        transfers(m,dy);
    }
};
thread_local Study* active = nullptr;
} // namespace probe

extern "C" SEXP probe_make(SEXP food, SEXP v, SEXP layout, SEXP feed) {
    BEGIN_RCPP
    return Rcpp::XPtr<probe::Study>(new probe::Study(food,v,Rcpp::as<std::string>(layout),
                                                     Rcpp::as<std::string>(feed)),true);
    END_RCPP
}
extern "C" SEXP probe_bytes(SEXP ptr) {
    BEGIN_RCPP
    Rcpp::XPtr<probe::Study> p(ptr);
    return Rcpp::wrap(static_cast<double>(p->access.storage()));
    END_RCPP
}
extern "C" SEXP probe_rate(SEXP ptr, SEXP y, SEXP mask) {
    BEGIN_RCPP
    Rcpp::XPtr<probe::Study> p(ptr);
    Rcpp::NumericVector state(y), result(p->states());
    p->live = Rcpp::as<endr::Indices>(mask);
    p->evaluate(state.begin(),result.begin());
    std::fill(p->live.begin(),p->live.end(),1);
    return result;
    END_RCPP
}
extern "C" SEXP probe_time(SEXP ptr, SEXP states, SEXP count, SEXP only_food) {
    BEGIN_RCPP
    Rcpp::XPtr<probe::Study> p(ptr);
    Rcpp::NumericMatrix bank(states);
    const bool only = Rcpp::as<bool>(only_food);
    const int n = Rcpp::as<int>(count);
    endr::Vec result(p->states());
    double checksum = 0;
    auto begin = probe::Clock::now();
    for (int i = 0; i < n; ++i) {
        p->evaluate(bank.begin() + (i % bank.ncol()) * bank.nrow(),result.data(),only);
        checksum += result[i % (only ? p->species : p->states())];
    }
    auto end = probe::Clock::now();
    if (!std::isfinite(checksum)) Rcpp::stop("Nonfinite timed derivative.");
    return Rcpp::wrap(std::chrono::duration<double,std::micro>(end-begin).count()/n);
    END_RCPP
}
extern "C" SEXP probe_bind(SEXP ptr) {
    if (Rf_isNull(ptr)) { probe::active = nullptr; return R_NilValue; }
    probe::active = static_cast<probe::Study*>(R_ExternalPtrAddr(ptr));
    probe::active->calls = 0;
    return R_NilValue;
}
extern "C" SEXP probe_calls() { return Rf_ScalarInteger(probe::active->calls); }
extern "C" void probe_rhs(int* n, double*, double* y, double* dy, double*, int*) {
    auto* p = probe::active;
    if (!p || *n != p->states()) { std::fill_n(dy,*n,R_NaN); return; }
    ++p->calls;
    p->evaluate(y,dy);
}

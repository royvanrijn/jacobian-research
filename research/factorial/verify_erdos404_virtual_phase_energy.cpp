// Exact bounded phase-energy experiment for factorial carry windows.
#include <algorithm>
#include <bit>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <queue>
#include <random>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace {
using Word = std::uint64_t;
using Wide = unsigned __int128;
using Index = std::uint32_t;
constexpr unsigned grid = 1u << 15;
constexpr Word energy_scale = Word(1) << 22;
constexpr Word mass_scale = Word(1) << 52;

Word power(Word p, unsigned e) {
    Word result = 1;
    while (e--) result *= p;
    return result;
}

Word down(Wide x, Word q) { return x / q; }
Word up(Wide x, Word q) { return (x + q - 1) / q; }
Word mul_up(Word x, Word y) { return up(Wide(x) * y, mass_scale); }

Wide dyadic_scale(Wide numerator, unsigned exponent, bool upper) {
    constexpr unsigned scale_bits = std::countr_zero(mass_scale);
    if (exponent <= scale_bits) return numerator << (scale_bits-exponent);
    const unsigned shift = exponent-scale_bits;
    if (upper) numerator += (Wide(1)<<shift)-1;
    return numerator >> shift;
}

// Integer upper bound via e^{-x} <= (1+x/256)^{-256}.
Word exp_upper(Word numerator, Word denominator) {
    const Word d = 256 * denominator;
    Word ret = up(Wide(mass_scale) * d, d + numerator);
    for (unsigned i = 0; i < 8; ++i) ret = mul_up(ret, ret);
    return ret;
}

struct Interval { Word lo, hi; };
struct PhaseTable {
    std::vector<Interval> point;

    PhaseTable() {
        for (unsigned j = 0; j <= grid/2; ++j) {
            Interval b;
            if (!(std::cin >> b.lo >> b.hi) || b.lo > b.hi || b.hi > energy_scale) {
                throw std::runtime_error("invalid phase interval table");
            }
            point.push_back(b);
        }
    }

    Interval energy(Word residue, Word modulus) const {
        const Word distance = std::min(residue, modulus - residue);
        const Word position = distance * grid;
        return {point[position / modulus].lo, point[up(position, modulus)].hi};
    }
};

std::vector<unsigned> free_offsets(unsigned p) {
    std::vector<unsigned> anchors;
    if (p == 257) anchors = {4,9,43,115,143,165,199,211,234};
    else if (p == 41) anchors = {0,2,3,4,5,10};
    else throw std::invalid_argument("expected prime 41 or 257");
    std::vector<unsigned> sites;
    for (unsigned j = 0; j < p; ++j) {
        if (std::find(anchors.begin(), anchors.end(), j) == anchors.end()) sites.push_back(j);
    }
    return sites;
}

unsigned valuation(Word x, unsigned p, unsigned ell) {
    if (!x) return ell;
    unsigned e = 0;
    while (x % p == 0) { x /= p; ++e; }
    return e;
}

std::vector<Word> separation(unsigned p, const std::vector<unsigned>& units) {
    std::vector<Word> out;
    for (unsigned c = 1; c < p; ++c) {
        Word sum = 0;
        for (unsigned v : units) {
            const unsigned residue = c * v % p;
            const Word distance = std::min(residue, p-residue);
            sum += 2 * distance * distance;
        }
        out.push_back(sum);
    }
    return out;
}

Word min_value(const std::vector<Word>& row) {
    return *std::min_element(row.begin(), row.end());
}

template<class Count>
std::vector<Count> model_counts(Word q, const std::vector<Word>& weights) {
    std::vector<Count> cur(q), next(q);
    cur[0] = 1;
    for (Word shift : weights) {
        for (Word i = 0; i < shift; ++i) next[i] = cur[i] + cur[i+q-shift];
        for (Word i = shift; i < q; ++i) next[i] = cur[i] + cur[i-shift];
        cur.swap(next);
    }
    return cur;
}

Wide square_sum(const auto& counts) {
    Wide energy = 0;
    for (auto v : counts) energy += Wide(v)*v;
    return energy;
}

Wide shell_numerator(const std::vector<Word>& weights, unsigned p, Word q) {
    if (weights.size() > 50) throw std::runtime_error("mask counts exceed the calibrated word budget");
    const Word parent = q / p;
    std::vector<Word> coarse(parent);
    Wide fine = 0;
    if (weights.size() <= 26) {
        std::vector<Index> counts(q);
        Word residue = 0;
        for (Word step = 0; step < (Word(1) << weights.size()); ++step) {
            if (step) {
                const Word weight = weights[std::countr_zero(step)];
                const bool plus = (step ^ (step >> 1)) & (step & -step);
                residue += plus ? weight : q - weight;
                if (residue >= q) residue -= q;
            }
            fine += 2 * Word(counts[residue]++) + 1;
            ++coarse[residue % parent];
        }
    } else {
        const auto counts = model_counts<Word>(q, weights);
        fine = square_sum(counts);
        for (Word offset = 0; offset < q; offset += parent) {
            for (Word i = 0; i < parent; ++i) coarse[i] += counts[offset+i];
        }
    }
    const Wide coarse_energy = square_sum(coarse);
    if (q * fine < parent * coarse_energy) throw std::runtime_error("negative shell mass");
    return q * fine - parent * coarse_energy;
}

struct Layer {
    unsigned level;
    std::vector<Word> weights;
    Word basic, profile, half, exact;
    std::vector<Word> profile_at_least;

    std::vector<Word> profile_values(unsigned p) const {
        const Word divisor = power(p, level);
        std::vector<unsigned> units;
        for (Word w : weights) units.push_back(w / divisor % p);
        auto bounds = separation(p, units);
        for (auto& delta : bounds) delta = down(Wide(delta) * energy_scale, p * p);
        return bounds;
    }

    std::vector<Word> profile_bounds(const std::vector<Word>& deltas, unsigned p,
                                     unsigned lambda_divisor, unsigned intervals) {
        // m is represented in twice the energy scale, so Delta(c)/2 is exact.
        const auto evaluate = [&](Word m) {
            Word bound = exp_upper(m, 2 * energy_scale * lambda_divisor);
            for (Word delta : deltas) {
                const Word low = 2*delta > m ? std::max(m, 2*delta-m) : m;
                bound += exp_upper(low, 2 * energy_scale * lambda_divisor);
            }
            return std::min(bound, p * mass_scale);
        };
        auto breakpoints = deltas;
        std::sort(breakpoints.begin(), breakpoints.end());
        breakpoints.erase(std::unique(breakpoints.begin(), breakpoints.end()), breakpoints.end());
        std::vector<Word> suffix(breakpoints.size()+1);
        for (std::size_t j = breakpoints.size(); j; --j) {
            suffix[j-1] = std::max(suffix[j],evaluate(breakpoints[j-1]));
        }
        std::vector<Word> result;
        for (unsigned j = 0; j <= intervals; ++j) {
            const Word m = j * (energy_scale/8);
            const auto next = std::lower_bound(breakpoints.begin(),breakpoints.end(),m);
            result.push_back(std::max(evaluate(m), suffix[next-breakpoints.begin()]));
        }
        return result;
    }

    void transfers(unsigned p) {
        const auto deltas = profile_values(p);
        const Word delta = min_value(deltas);
        basic = std::max(mass_scale + (p-1)*exp_upper(delta, energy_scale),
                         p * exp_upper(delta, 2*energy_scale));
        profile_at_least = profile_bounds(deltas,p,1, level == 0 ? 16*weights.size() : 0);
        profile = profile_at_least[0];
        half = profile_bounds(deltas,p,2,0)[0];
        const Word divisor = power(p,level);
        std::vector<Word> units;
        for (Word w : weights) units.push_back(w/divisor%p);
        exact = dyadic_scale(p * square_sum(model_counts<Word>(p,units)),
                             2*weights.size(),true);
    }
};

struct Row {
    Word residue, norm;
    unsigned e;
    Index left = 0, right = 0;
};

struct Forest {
    std::vector<Row> nodes{{0,1,0}};
    std::vector<Index> roots;

    void promote(unsigned ell, unsigned p, Word q, unsigned coeff, unsigned rounds) {
        struct Candidate { Index a,b; Row row; };
        for (unsigned round = 0; round < rounds; ++round) {
            std::vector<Candidate> candidates;
            for (Index i = 0; i < roots.size(); ++i) {
                const Row& x = nodes[roots[i]];
                for (Index j = i+1; j < roots.size(); ++j) {
                    const Row& y = nodes[roots[j]];
                    if (x.e != y.e) continue;
                    for (int a = 1; a <= int(coeff); ++a) {
                        for (int b = -int(coeff); b <= int(coeff); ++b) {
                            if (!b || std::gcd(a, b) != 1) continue;
                            const Word norm = a*a*x.norm+b*b*y.norm;
                            if (norm > 4096) continue;
                            const Word w = (a*std::int64_t(x.residue) + b*std::int64_t(y.residue)
                                            + std::int64_t(coeff*q)) % q;
                            if (!w) continue;
                            const unsigned e = valuation(w, p, ell);
                            if (e <= x.e) continue;
                            candidates.push_back({i,j,{w,norm,e,roots[i],roots[j]}});
                        }
                    }
                }
            }
            std::sort(candidates.begin(), candidates.end(), [this](const Candidate& a, const Candidate& b) {
                const Word cost_a = a.row.norm * (b.row.e - nodes[roots[b.a]].e);
                const Word cost_b = b.row.norm * (a.row.e - nodes[roots[a.a]].e);
                if (cost_a != cost_b) return cost_a < cost_b;
                if (a.row.e != b.row.e) return a.row.e > b.row.e;
                return std::tie(a.a,a.b,a.row.residue) < std::tie(b.a,b.b,b.row.residue);
            });
            std::vector<bool> used(roots.size());
            std::vector<Index> next;
            for (const auto& c : candidates) {
                if (used[c.a] || used[c.b]) continue;
                used[c.a] = used[c.b] = true;
                next.push_back(nodes.size());
                nodes.push_back(c.row);
            }
            if (next.empty()) break;
            for (Index i = 0; i < roots.size(); ++i) {
                if (!used[i]) next.push_back(roots[i]);
            }
            roots = std::move(next);
        }
    }

    Word lower(Index j, Word a, unsigned remaining, Word q, const PhaseTable& phases) const {
        const Row& row = nodes[j];
        if (row.e < remaining || !row.left) return 0;
        const Word own = phases.energy(a * row.residue % q, q).lo / row.norm;
        return std::max(own, lower(row.left,a,remaining,q,phases)
                           + lower(row.right,a,remaining,q,phases));
    }

    Word lower(Word a, unsigned remaining, Word q, const PhaseTable& phases) const {
        Word result = 0;
        for (Index j : roots) result += lower(j,a,remaining,q,phases);
        return result;
    }
};


struct Prefix {
    Word lo = 0, hi = 0, low_mass = mass_scale, high_mass = mass_scale;
};

Prefix extend(Prefix result, const Layer& layer, Word a, Word q, const PhaseTable& phases) {
    for (Word w : layer.weights) {
        const auto bounds = phases.energy(a * w % q, q);
        result.lo += bounds.lo;
        result.hi += bounds.hi;
        const Word lo = energy_scale - bounds.hi;
        const Word hi = energy_scale - bounds.lo;
        result.low_mass = down(Wide(result.low_mass) * lo, energy_scale);
        result.high_mass = up(Wide(result.high_mass) * hi, energy_scale);
    }
    return result;
}

long double display_mass(Wide value) {
    return static_cast<long double>(value) / mass_scale;
}

struct Search {
    unsigned p, ell;
    Word q, cutoff;
    const PhaseTable& phases;
    const std::vector<Layer>& layers;
    const std::vector<Forest>* rows;
    std::vector<Word> modulus;
    Wide mass_lo = 0, mass_hi = 0;
    Word leaves = 0, possible = 0, definite = 0, pruned = 0, nodes = 0;

    void visit(Word a, unsigned depth, Prefix current) {
        ++nodes;
        if (depth) current = extend(current, layers[ell-depth], a, q, phases);
        Word bound = current.lo;
        if (rows && depth) {
            for (unsigned e = 0; e < ell-depth; ++e) {
                bound += (*rows)[e].lower(a, ell-depth, q, phases);
            }
        }
        if (bound > cutoff) {
            ++pruned;
            return;
        }
        if (depth == ell) {
            ++leaves;
            ++possible;
            mass_hi += current.high_mass;
            if (current.hi <= cutoff) {
                ++definite;
                mass_lo += current.low_mass;
            }
            return;
        }
        // Take one member of each conjugate pair by its low nonzero digit.
        const unsigned begin = depth == 0 ? 1 : 0;
        const unsigned end = depth == 0 ? (p+1)/2 : p;
        for (unsigned d = begin; d < end; ++d) visit(a+d*modulus[depth],depth+1,current);
    }

    void run(const char* label) {
        modulus.push_back(1);
        for (unsigned k = 1; k < ell; ++k) modulus.push_back(modulus.back()*p);
        visit(0,0,{});
        std::cout << "  tree " << label << ": nodes " << nodes << ", pruned " << pruned
                  << ", leaves " << 2*leaves << ", exceptional [" << 2*definite << ','
                  << 2*possible << "], mass [" << display_mass(2*mass_lo) << ','
                  << display_mass(2*mass_hi) << "]\n";
    }
};

// A raw signed difference has coefficients 0,+1,-1 with weights 1/2,1/4,1/4.
// Aggregate 0 and the two orientations of a congruence as a single Fourier
// coefficient. Disjoint blocks can be convolved without reusing any sites.
struct ShortRows {
    struct Block { Word residue, mask; };
    std::vector<Block> blocks;
    std::vector<Interval> multiplier;
    std::vector<Word> weight_lo, weight_hi;

    ShortRows(const std::vector<Word>& weights, unsigned p, Word q) {
        const auto append = [&](Word mask, Word residue) {
            if (residue && residue%p == 0) blocks.push_back({residue,mask});
        };
        for (unsigned i = 0; i < weights.size(); ++i) {
            for (unsigned j = i+1; j < weights.size(); ++j) {
                for (Word sign : {Word(1),q-1}) {
                    const Word a = (weights[i]+sign*weights[j])%q;
                    const Word mask = (Word(1)<<i)|(Word(1)<<j);
                    append(mask,a);
                    for (unsigned k = j+1; k < weights.size(); ++k) {
                        append(mask|(Word(1)<<k),(a+weights[k])%q);
                        append(mask|(Word(1)<<k),(a+q-weights[k])%q);
                    }
                }
            }
        }
        const auto score = [&](const Block& row) {
            return std::tuple(std::popcount(row.mask), -int(valuation(row.residue,p,10)),
                              row.mask,row.residue);
        };
        std::sort(blocks.begin(),blocks.end(),[&](const Block& a, const Block& b) {
            return score(a) < score(b);
        });
        Word used = 0;
        // Cap inclusion-exclusion at eight disjoint short rows.
        unsigned kept = 0;
        std::erase_if(blocks,[&](const Block& row) {
            if ((used&row.mask) || kept == 8) return true;
            used |= row.mask;
            ++kept;
            return false;
        });
        multiplier.resize(Word(1)<<blocks.size());
        weight_lo.resize(multiplier.size());
        weight_hi.resize(multiplier.size());
        for (Word mask = 0; mask < multiplier.size(); ++mask) {
            Word marked = 0;
            for (unsigned j = 0; j < blocks.size(); ++j)
                if ((mask>>j)&1) marked |= blocks[j].mask;
            std::vector<Word> remaining;
            for (unsigned j = 0; j < weights.size(); ++j)
                if (!((marked>>j)&1)) remaining.push_back(weights[j]%p);
            const Wide numerator = p*square_sum(model_counts<Word>(p,remaining))
                                   *(Word(1)<<(2*std::popcount(mask)));
            const unsigned exponent = 2*weights.size();
            multiplier[mask] = {Word(dyadic_scale(numerator,exponent,false)),
                                Word(dyadic_scale(numerator,exponent,true))};
        }
    }

    Word bound(Word a, Word q, const PhaseTable& phases) {
        for (unsigned j = 0; j < blocks.size(); ++j) {
            const Word v = phases.energy(a*blocks[j].residue%q,q).lo;
            // Each block supplies the exact rational deficit using v as
            // a certified lower phase. The alternating expansion below is
            // rounded up on even terms and rounded down on odd terms.
            weight_lo[Word(1)<<j] = weight_hi[Word(1)<<j] = v;
        }
        weight_lo[0] = weight_hi[0] = energy_scale;
        __int128 result = multiplier[0].hi;
        for (Word mask = 1; mask < multiplier.size(); ++mask) {
            const Word bit = mask&-mask;
            const Word rest = mask^bit;
            weight_lo[mask] = down(Wide(weight_lo[rest])*weight_lo[bit],energy_scale);
            weight_hi[mask] = up(Wide(weight_hi[rest])*weight_hi[bit],energy_scale);
            if (std::popcount(mask)%2) {
                result -= down(Wide(multiplier[mask].lo)*weight_lo[mask],energy_scale);
            } else {
                result += up(Wide(multiplier[mask].hi)*weight_hi[mask],energy_scale);
            }
        }
        if (result < 0) throw std::runtime_error("invalid signed-block sum");
        return result;
    }
};

// Pair mask-list entries within a digit class. Their masks may overlap
// physically: the triangle inequality is used in each catalogue bucket.
struct MaskCatalogue {
    std::vector<std::vector<Word>> differences;
    std::vector<Word> sizes, selected;
    Word coarse_energy = 0;
    unsigned exponent = 0;

    MaskCatalogue(const std::vector<Word>& weights, unsigned p, Word q) {
        if (weights.size() > 12) return;
        exponent = 2*weights.size()+2*std::countr_zero(energy_scale);
        std::vector<Word> sums{0};
        for (Word w : weights) {
            const std::size_t old = sums.size();
            for (std::size_t j = 0; j < old; ++j) sums.push_back((sums[j]+w)%q);
        }
        std::vector<std::vector<Word>> buckets(p);
        for (Word n : sums) buckets[n%p].push_back(n);
        differences.resize(p);
        sizes.resize(p);
        for (unsigned j = 0; j < p; ++j) {
            auto& row = buckets[j];
            std::sort(row.begin(),row.end());
            sizes[j] = row.size();
            coarse_energy += sizes[j]*sizes[j];
            for (unsigned i = 0; i < row.size()/2; ++i) {
                differences[j].push_back(row[row.size()-1-i]-row[i]);
            }
            for (std::size_t i = 0; i < row.size(); ++i) {
                for (std::size_t k = i+1; k < row.size(); ++k) {
                    if (row[k] != row[i]) selected.push_back(row[k]-row[i]);
                }
            }
        }
        // Keep multiplicities, since these differences index distinct pairs.
        // Select the highest valuations within a fixed per-prefix budget.
        std::sort(selected.begin(),selected.end(),[&](Word a,Word b) {
            return std::pair(valuation(a,p,10),a) > std::pair(valuation(b,p,10),b);
        });
        if (selected.size() > 2*sums.size()) selected.resize(2*sums.size());
    }

    Word bound(Word a, unsigned p, Word q, const PhaseTable& phases) const {
        if (sizes.empty()) return p*mass_scale;
        Wide sum = 0;
        for (unsigned j = 0; j < p; ++j) {
            Word count = sizes[j]*energy_scale;
            for (Word w : differences[j]) count -= phases.energy(a*w%q,q).lo;
            sum += Wide(count)*count;
        }
        Word difference_energy = 0;
        for (Word w : selected) difference_energy += phases.energy(a*w%q,q).lo;
        const Word square_mass = coarse_energy*energy_scale;
        if (4*difference_energy > square_mass)
            throw std::runtime_error("invalid aggregate Fourier deficit");
        const Word selected_bound = dyadic_scale(Wide(p)*(square_mass-4*difference_energy),
                                                  exponent-std::countr_zero(energy_scale),true);
        return std::min(Word(dyadic_scale(p*sum,exponent,true)),selected_bound);
    }
};

Wide last_digit_majorant(unsigned p, unsigned ell, Word q, const PhaseTable& phases,
                         const std::vector<Layer>& layers, const std::vector<Forest>& pairs,
                         const std::vector<Forest>& recursive) {
    Wide simple = 0, profile = 0, pair_bound = 0, recursive_bound = 0, zero = 0, deficit = 0, joint = 0, grouped = 0;
    Word pair_effect = 0, recursive_effect = 0;
    const Layer& first = layers[0];
    ShortRows blocks(first.weights,p,q);
    const MaskCatalogue catalogue(first.weights,p,q);
    using Retained = std::tuple<Word,Word,Word>; // bound, prefix, fixed mass
    std::priority_queue<Retained,std::vector<Retained>,std::greater<Retained>> refine;
    std::vector<Word> aligned;
    for (std::size_t i = 0; i < first.weights.size(); ++i) {
        for (std::size_t j = i+1; j < first.weights.size(); ++j) {
            const Word a = first.weights[i], b = first.weights[j];
            if (a%p == b%p) aligned.push_back((a+q-b)%q);
            if ((a+b)%p == 0) aligned.push_back((a+b)%q);
        }
    }
    std::erase(aligned,Word(0));
    std::sort(aligned.begin(),aligned.end());
    aligned.erase(std::unique(aligned.begin(),aligned.end()),aligned.end());
    for (Word a = 1; a < q/p; ++a) {
        const auto digit = a % p;
        if (!digit || digit > p/2) continue;
        Prefix prefix;
        for (unsigned e = 1; e < ell; ++e) prefix = extend(prefix, layers[e],a,q,phases);
        const auto apply_rows = [&](const Forest& forest) {
            if (first.weights.empty()) return p*mass_scale;
            const Word v = forest.lower(a,1,q,phases);
            return std::min({first.profile_at_least[v/(energy_scale/16)],
                             p * exp_upper(v, energy_scale),
                             mul_up(first.half, exp_upper(v, 2*energy_scale))});
        };
        const Word pa = apply_rows(pairs[0]);
        const Word rec = apply_rows(recursive[0]);
        pair_effect += (pa < first.profile);
        recursive_effect += (rec < first.profile);
        simple += mul_up(prefix.high_mass, first.basic);
        profile += mul_up(prefix.high_mass, first.profile);
        pair_bound += mul_up(prefix.high_mass, pa);
        recursive_bound += mul_up(prefix.high_mass, rec);
        zero += mul_up(prefix.high_mass, first.exact);
        Word strongest = 0;
        for (Word w : aligned) strongest = std::max(strongest, phases.energy(a*w%q,q).lo);
        const Word mixed = up(Wide(first.exact)*(4*energy_scale-strongest), 4*energy_scale);
        deficit += mul_up(prefix.high_mass,mixed);
        const Word short_bound = std::min(mixed,blocks.bound(a,q,phases));
        joint += mul_up(prefix.high_mass,short_bound);
        const Word cat_bound = catalogue.bound(a,p,q,phases);
        const Word combined = mul_up(prefix.high_mass,std::min(short_bound,cat_bound));
        grouped += combined;
        if (refine.size() < 64 || combined > std::get<0>(refine.top())) {
            refine.emplace(combined,a,prefix.high_mass);
            if (refine.size() > 64) refine.pop();
        }
    }
    std::cout << "  last-digit absolute majorants " << display_mass(2*simple) << ' '
              << display_mass(2*profile) << ' ' << display_mass(2*pair_bound) << ' '
              << display_mass(2*recursive_bound) << "; improved conjugate prefixes "
              << pair_effect << ' ' << recursive_effect << '\n';
    std::cout << "  zero-intercept and signed-pair majorants " << display_mass(2*zero)
              << ' ' << display_mass(2*deficit) << ", nonzero virtual candidates "
              << aligned.size() << '\n';
    Wide refined = grouped;
    const auto selected = refine.size();
    while (!refine.empty()) {
        const auto [bound,a,fixed] = refine.top();
        refine.pop();
        Word leaf_total = 0;
        for (unsigned d = 0; d < p; ++d) {
            Prefix value;
            value.high_mass = fixed;
            leaf_total += extend(value,first,a+d*(q/p),q,phases).high_mass;
        }
        if (leaf_total < bound) refined -= bound - leaf_total;
    }
    std::cout << "  joint short-row majorant " << display_mass(2*joint)
              << ", with mask catalogue " << display_mass(2*grouped)
              << ", refined " << display_mass(2*refined) << " after " << selected
              << " conjugate prefixes (blocks " << blocks.blocks.size() << ")"
              << (2*refined < mass_scale ? " [certified below one]\n" : "\n");
    return 2*refined;
}

void pair_classes_257() {
    constexpr unsigned p = 257;
    const auto offsets = free_offsets(p);
    std::vector<unsigned> inverse(p);
    inverse[1] = 1;
    for (unsigned j = 2; j < p; ++j) inverse[j] = p - (p/j)*inverse[p%j] % p;
    std::vector<unsigned> totals(p), nonzero;
    unsigned nonsingular = 0, singular = 0;
    for (unsigned first : offsets) {
        for (unsigned last : offsets) {
            if (last <= first) continue;
            unsigned unit = 1, harmonic = 0;
            for (unsigned j = first+1; j <= last; ++j) {
                unit = unit*j % (p*p);
                harmonic = (harmonic+inverse[j])%p;
            }
            if (unit%p != 1 && unit%p != p-1) continue;
            const unsigned reference = unit%p == 1 ? 1 : p*p-1;
            const unsigned constant = ((unit+p*p-reference)%(p*p))/p;
            const unsigned slope = unit*harmonic%p;
            if (slope) {
                ++nonsingular;
                ++totals[((p-constant)*inverse[slope])%p];
            } else {
                ++singular;
                nonzero.push_back(constant);
            }
        }
    }
    std::vector<unsigned> hist(p);
    for (unsigned n : totals) ++hist[n];
    const unsigned maximum = *std::max_element(totals.begin(),totals.end());
    std::cout << "257 eligible pairs " << nonsingular << " nonsingular, " << singular
              << " singular with constants";
    for (unsigned c : nonzero) std::cout << ' ' << c;
    std::cout << "; second-digit class histogram";
    for (unsigned i = 0; i <= maximum; ++i) std::cout << ' ' << hist[i];
    std::cout << '\n';
}

struct Layout {
    unsigned p, n;
    std::vector<unsigned> free;
    std::vector<Word> weights;
    std::vector<unsigned> group;

    Layout(unsigned prime, unsigned families) : p(prime), n(families), free(free_offsets(p)), weights(p,1) {
        for (unsigned j = 1; j < p; ++j) weights[j] = weights[j-1]*j % (p*p);
        for (unsigned j = 0; j < free.size(); ++j) group.push_back(j % n);
    }

    std::vector<std::vector<Word>> scores() const {
        std::vector<std::vector<Word>> result;
        for (unsigned i = 0; i < n; ++i) {
            std::vector<unsigned> units;
            for (unsigned j = 0; j < free.size(); ++j)
                if (group[j] == i) units.push_back(weights[free[j]] % p);
            result.push_back(separation(p, units));
        }
        return result;
    }

    void report(const char* label) const {
        const auto rows = scores();
        std::cout << label << " separation numerators:";
        for (const auto& row : rows) std::cout << ' ' << min_value(row);
        std::cout << " / " << p*p << "\n";
        std::cout << "  normalized collisions at two digits:";
        for (unsigned i = 0; i < n; ++i) {
            std::vector<Word> unit_weights;
            for (unsigned j = 0; j < free.size(); ++j) {
                if (group[j] == i) unit_weights.push_back(weights[free[j]]);
            }
            const auto mod2 = model_counts<Word>(p*p, unit_weights);
            std::vector<Word> mod1(p);
            for (unsigned j = 0; j < p*p; ++j) mod1[j%p] += mod2[j];
            std::cout << ' ' << static_cast<long double>(p * square_sum(mod2)) /
                                     static_cast<long double>(square_sum(mod1));
        }
        std::cout << "\n";
    }

    void improve(unsigned attempts) {
        auto rows = scores();
        std::vector<std::vector<Word>> terms;
        for (unsigned j : free) terms.push_back(separation(p,{unsigned(weights[j] % p)}));
        const auto objective = [](const auto& rows) {
            std::vector<Word> mins;
            for (const auto& row : rows) mins.push_back(min_value(row));
            std::sort(mins.begin(), mins.end());
            return mins;
        };
        auto best = objective(rows);
        std::mt19937 engine(404257);
        for (unsigned step = 0; step < attempts; ++step) {
            const unsigned i = engine()%free.size(), j = engine()%free.size();
            const auto a = group[i], b = group[j];
            if (a == b) continue;
            const auto shift = [&](bool apply) {
                for (unsigned k = 0; k < p-1; ++k) {
                    const auto old = apply ? terms[i][k] : terms[j][k];
                    const auto next = apply ? terms[j][k] : terms[i][k];
                    rows[a][k] = rows[a][k] - old + next;
                    rows[b][k] = rows[b][k] - next + old;
                }
            };
            shift(true);
            auto candidate = objective(rows);
            if (candidate > best) {
                best = std::move(candidate);
                std::swap(group[i],group[j]);
            } else shift(false);
        }
    }
};

void scan(unsigned p, unsigned width_layers, unsigned depth, unsigned ell, unsigned unit,
          unsigned groups, unsigned group, unsigned threshold, unsigned coeff, unsigned swaps) {
    if (width_layers >= p || ell < 2 || ell > (p == 257 ? 3 : 5) || groups < 2
        || group >= groups || coeff == 0 || coeff > 16 || depth == 0 || depth < width_layers-1) {
        throw std::invalid_argument("experiment outside the calibrated range");
    }
    const Word q = power(p,ell), width = p*width_layers;
    const Word boundary = depth >= ell ? 0 : power(p,depth)*unit % q;
    Layout layout(p, groups);
    layout.improve(swaps);
    const auto& sites = layout.free;
    if (sites.size() < groups) throw std::invalid_argument("empty layout");
    std::vector<bool> used(p);
    for (unsigned j = 0; j < sites.size(); ++j)
        if (layout.group[j] == group) used[sites[j]] = true;
    std::vector<std::pair<Word,unsigned>> actual;
    Word weight = 1;
    for (Word j = 0; j < width; ++j) {
        if (j) weight = weight * ((q+boundary+j-width) % q) % q;
        if (used[j%p]) {
            const unsigned e = valuation(weight,p,ell);
            if (e >= ell) throw std::invalid_argument("zero normalized weight in calibrated window");
            actual.emplace_back(weight,e);
        }
    }
    if (actual.size() > 50) throw std::invalid_argument("too many masks for exact reference count");
    const PhaseTable phases;
    std::cout << "p=" << p << " W=" << width << " r=" << depth << " ell=" << ell
              << " u=" << unit << " reservoir " << group << '/' << groups
              << " sites " << actual.size() << " cutoff " << threshold
              << " coefficients " << coeff << " swaps " << swaps << '\n';

    for (unsigned model = 0; model < 3; ++model) {
        const char* names[] = {"valuation", "top-truncated", "factorial"};
        std::vector<Layer> layers(ell);
        std::vector<Forest> base(ell);
        std::vector<Word> weights;
        for (unsigned e = 0; e < ell; ++e) layers[e].level = e;
        for (auto [w,e] : actual) {
            if (model == 0) w = power(p,e);
            if (model == 1 && e < ell-1) w %= q/p;
            weights.push_back(w);
            layers[e].weights.push_back(w);
            base[e].roots.push_back(base[e].nodes.size());
            base[e].nodes.push_back({w,1,e});
        }
        for (auto& layer : layers) layer.transfers(p);
        auto pair = base;
        auto rec = base;
        for (auto& forest : pair) forest.promote(ell,p,q,coeff,1);
        for (auto& forest : rec) forest.promote(ell,p,q,coeff,ell);
        auto print_rows = [&](const std::vector<Forest>& lists) {
            unsigned count = 0, best = 0;
            for (const auto& f : lists) {
                for (const Row& row : f.nodes) {
                    if (row.left) { ++count; best = std::max(best, row.e); }
                }
            }
            std::cout << count << '@' << best;
        };
        std::cout << names[model] << ": virtual rows ";
        print_rows(pair);
        std::cout << ' ';
        print_rows(rec);
        const auto numerator = shell_numerator(weights,p,q);
        const unsigned exponent = 2*weights.size();
        std::cout << ", exact absolute shell mass " << static_cast<long double>(numerator)
                   / static_cast<long double>(Wide(1)<<exponent) << '\n';
        const auto majorant = last_digit_majorant(p,ell,q,phases,layers,pair,rec);
        if (majorant < dyadic_scale(numerator,exponent,true)) {
            throw std::runtime_error("last-digit bound falls below the exact shell mass");
        }
        const Word cut = threshold*energy_scale;
        Search{p,ell,q,cut,phases,layers,nullptr,{}}.run("raw");
        Search{p,ell,q,cut,phases,layers,&pair,{}}.run("paired");
        Search{p,ell,q,cut,phases,layers,&rec,{}}.run("recursive");
        std::cout << std::flush;
    }
}
} // namespace

int main(int argc, char** argv) {
    std::cout << std::setprecision(11);
    if (argc == 3 && std::string(argv[1]) == "layout") {
        Layout layout(257,10);
        layout.report("alternating");
        pair_classes_257();
        layout.improve(std::stoul(argv[2]));
        layout.report("optimized");
        return 0;
    }
    if (argc != 12 || std::string(argv[1]) != "scan")
        throw std::invalid_argument("usage: layout swaps | scan p layers r ell u groups group cutoff coefficient swaps");
    scan(std::stoul(argv[2]),std::stoul(argv[3]),std::stoul(argv[4]),std::stoul(argv[5]),
         std::stoul(argv[6]),std::stoul(argv[7]),std::stoul(argv[8]),std::stoul(argv[9]),
         std::stoul(argv[10]),std::stoul(argv[11]));
}

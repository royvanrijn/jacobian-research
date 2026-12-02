#include "erdos404_prime41_size12_weights.hpp"

#include <algorithm>
#include <bit>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <random>
#include <string>
#include <vector>

namespace {
constexpr Word index_bits = 28;
constexpr Word index_mask = (Word(1) << index_bits) - 1;
constexpr Word high_flag = Word(1) << 63;
constexpr auto powp = [] {
    std::array<Wide, 24> values{1};
    for (unsigned j = 1; j < values.size(); ++j) values[j] = p * values[j-1];
    return values;
}();

struct Dual {
    Wide a_low = 0;
    Word high = 0;
    Word b_low = 0;

    Residue constant() const { return {a_low, high & (high_flag - 1)}; }
    Wide derivative() const { return b_low + (Wide(high >> 63) << 64); }

    static Dual pack(Residue a, Wide b) {
        return {a.low, a.high | (Word(b >> 64) << 63), Word(b)};
    }

    Dual operator+(const Dual& other) const {
        auto b = derivative() + other.derivative();
        if (b >= powp[12]) b -= powp[12];
        return pack(constant() + other.constant(), b);
    }

    Dual negative() const {
        auto a = constant();
        if (a.low == 0) a.high = a.high == 0 ? 0 : upper_order - a.high;
        else a = {low_cutoff - a.low, upper_order - 1 - a.high};
        const auto b = derivative();
        return pack(a, b == 0 ? 0 : powp[12] - b);
    }
};

struct Plan {
    unsigned first, last, a, b;
    int left, right;
};

struct Catalogue {
    unsigned terms = 11*p;
    Wide constant_class = 0;
    Wide derivative_class = 0;
    Wide origin = 0;
    unsigned parameter_digits = 0;
    int row = -1;
    int parameter = -1;
    unsigned digit = 0;

    unsigned depth() const { return terms/p - 1; }
    unsigned count() const { return 35*depth() - 57; }
    unsigned a_cut() const { return depth() + 8; }
    unsigned b_cut() const { return depth() - std::min(depth(), 4+parameter_digits); }
    unsigned slope_guard() const { return depth()-1-parameter_digits; }
    unsigned slope_scale() const { return 4+parameter_digits-std::min(depth(), 4+parameter_digits); }
};

// Require children to precede a parent and to partition its interval.
void verify_plan(const std::vector<Plan>& plan, const Catalogue& catalogue) {
    if (plan.empty()) throw std::runtime_error("empty join plan");
    for (unsigned i = 0; i < plan.size(); ++i) {
        const auto& node = plan[i];
        if (node.first >= node.last || node.last > catalogue.count() ||
            node.a > catalogue.a_cut() || node.b >= catalogue.depth()) {
            throw std::runtime_error("invalid join plan range or cut");
        }
        if (node.left == -1 && node.right == -1) {
            if (node.last - node.first > 24) throw std::runtime_error("join-plan leaf is too large");
            continue;
        }
        if (node.left < 0 || node.right < 0 || unsigned(node.left) >= i || unsigned(node.right) >= i) {
            throw std::runtime_error("invalid join-plan children");
        }
        const auto& left = plan[node.left];
        const auto& right = plan[node.right];
        if (left.first != node.first || left.last != right.first || right.last != node.last ||
            std::min(left.a, right.a) > node.a || std::min(left.b, right.b) > node.b) {
            throw std::runtime_error("incompatible join-plan children");
        }
    }
    const auto& root = plan.back();
    if (root.first != 0 || root.last != catalogue.count() || root.a != catalogue.a_cut() ||
        root.b < catalogue.b_cut() || root.left < 0) throw std::runtime_error("invalid root cuts");
    if (catalogue.constant_class >= powp[root.a] || catalogue.derivative_class >= powp[root.b])
        throw std::runtime_error("lower class must be a canonical residue");
    if (catalogue.parameter >= 0 && root.b < catalogue.slope_guard())
        throw std::runtime_error("targeting an output requires the final-digit derivative guard");
}

struct Node {
    Plan spec;
    std::vector<Dual> values;
    std::vector<Word> traces;
    std::unique_ptr<Node> left, right;
};

std::array<Dual,width> weights_at_base(const Catalogue& catalogue) {
    const unsigned catalogue_width=catalogue.terms;
    std::array<Dual,width> output{};
    output[0] = Dual::pack({1,0},0);
    for (unsigned i = 1; i < catalogue_width; ++i) {
        const unsigned k = catalogue_width-i;
        const auto previous = output[i-1];
        auto a = multiply(previous.constant(), k);
        auto a_mod_b = previous.a_low % powp[12];
        auto b = (powp[12] + a_mod_b - previous.derivative()*k % powp[12]) % powp[12];
        a = Dual::pack(a,0).negative().constant();
        output[i] = Dual::pack(a,b);
    }
    // At N=p^12(origin+p^s t) the affine part is exact in these windows.
    // The base shift is a multiple of p^12, so the low valuation bounds used
    // when building a join key still hold.
    const Wide base=powp[catalogue.depth()];
    for (unsigned i=0;i<catalogue_width;++i) {
        const Wide shift=powp[12]*(catalogue.origin*(output[i].derivative()%base)%base);
        const Residue constant_shift{shift%low_cutoff,Word(shift/low_cutoff)};
        output[i]=Dual::pack(output[i].constant()+constant_shift,output[i].derivative());
    }
    return output;
}

Wide a_mod(const Dual& value, unsigned digits) {
    if (digits <= 18) return value.a_low % powp[digits];
    return value.a_low + low_cutoff*(value.constant().high % powp[digits-18]);
}

bool valid(const Dual& value,const Plan& plan) {
    return a_mod(value,plan.a)==0 && value.derivative()%powp[plan.b]==0;
}

void enumerate_leaf(Node& node, const std::array<Dual,width>& weights, const std::vector<unsigned>& available) {
    const unsigned size=1U<<(node.spec.last-node.spec.first);
    std::vector<Dual> neg;
    for (unsigned i=node.spec.first;i<node.spec.last;++i) neg.push_back(weights[available[i]].negative());
    Dual value;
    unsigned mask=0;
    for (unsigned i=0;i<size;++i) {
        if (i) {
            const auto bit=std::countr_zero(i);
            mask^=1U<<bit;
            value=value+(((mask>>bit)&1U) ? weights[available[node.spec.first+bit]] : neg[bit]);
        }
        if (valid(value,node.spec)) {
            node.values.push_back(value);
            node.traces.push_back(mask);
        }
    }
}

struct Group {
    unsigned i,j,ie,je;
};

struct Join {
    const Node& left;
    const Node& right;
    std::vector<Wide> first,second;
    std::vector<Group> groups;
    Word total=0;

    Join(const Node& l,const Node& r,const Plan& out,const std::vector<unsigned>& free,
         Wide target_a=0,Wide target_b=0)
        :left(l),right(r) {
        const auto order=[&](const Plan& node) {
            const unsigned v=free[node.first]/p;
            return std::pair(std::max(v,node.a),std::max(node.b,v ? v-1+(node.a>v) : 0));
        };
        auto [la,lb]=order(l.spec);
        auto [ra,rb]=order(r.spec);
        auto a0=std::min({la,ra,out.a}), b0=std::min({lb,rb,out.b});
        if (out.a - a0 + out.b - b0 > 18)
            throw std::runtime_error("join key exceeds supported digits");
        if (target_a%powp[a0] || target_b%powp[b0]) return;
        const Wide ma=powp[out.a-a0], mb=powp[out.b-b0];
        target_a/=powp[a0];
        target_b/=powp[b0];
        auto build=[&](const Node& n,bool invert) {
            std::vector<Wide> array;
            array.reserve(n.values.size());
            for (unsigned i=0;i<n.values.size();++i) {
                const auto& value=n.values[i];
                Wide a=a_mod(value,out.a)/powp[a0];
                Wide b=(value.derivative()%powp[out.b])/powp[b0];
                if (invert) {
                    a=(a<=target_a ? target_a : target_a+ma)-a;
                    b=(b<=target_b ? target_b : target_b+mb)-b;
                }
                array.push_back(((Wide(a)*mb+b)<<index_bits)|i);
            }
            std::sort(array.begin(),array.end());
            return array;
        };
        first=build(l,false);
        second=build(r,true);
        unsigned i=0,j=0;
        while (i<first.size() && j<second.size()) {
            const auto a=first[i]>>index_bits, b=second[j]>>index_bits;
            if (a<b) {++i;continue;}
            if (a>b) {++j;continue;}
            unsigned ie=i+1,je=j+1;
            while (ie<first.size() && first[ie]>>index_bits==a) ++ie;
            while (je<second.size() && second[je]>>index_bits==a) ++je;
            groups.push_back({i,j,ie,je});
            total+=Word(ie-i)*(je-j);
            i=ie;j=je;
        }
    }

    template<typename Callback>
    void choose(Word keep,std::mt19937_64& rng,Callback&& cb) const {
        keep=std::min(keep,total);
        if (!keep) return;
        Word seen=0, selected=0;
        for (const auto& g:groups) {
            const Word size=Word(g.ie-g.i)*(g.je-g.j);
            const Word next_seen=seen+size;
            const Word next_selected=Wide(next_seen)*keep/total;
            const Word num=next_selected-selected;
            if (num==size) {
                for (unsigned i=g.i;i<g.ie;++i) for (unsigned j=g.j;j<g.je;++j) {
                    cb(first[i]&index_mask,second[j]&index_mask);
                }
            } else if (num) {
                Word shift=rng()%size;
                Word step=1+rng()%size;
                while (std::gcd(step,size)!=1) ++step;
                const Word right_count=g.je-g.j;
                for (Word k=0;k<num;++k) {
                    cb(first[g.i+shift/right_count]&index_mask,second[g.j+shift%right_count]&index_mask);
                    shift=(shift+step)%size;
                }
            }
            seen=next_seen;
            selected=next_selected;
        }
    }
};

std::unique_ptr<Node> make_node(unsigned id,const std::vector<Plan>& plan,const std::array<Dual,width>& weights,
    const std::vector<unsigned>& free,unsigned cap,std::mt19937_64& rng) {
    auto node=std::make_unique<Node>();
    node->spec=plan[id];
    const auto& spec=node->spec;
    if (spec.left<0) {
        enumerate_leaf(*node,weights,free);
        return node;
    }
    node->left=make_node(spec.left,plan,weights,free,cap,rng);
    node->right=make_node(spec.right,plan,weights,free,cap,rng);
    Join join(*node->left,*node->right,spec,free);
    node->values.reserve(std::min<Word>(cap,join.total));
    node->traces.reserve(std::min<Word>(cap,join.total));
    join.choose(cap,rng,[&](unsigned i,unsigned j) {
        const auto value=node->left->values[i]+node->right->values[j];
        if (node->values.size()<5 && !valid(value,spec)) throw std::runtime_error("invalid intermediate key");
        node->values.push_back(value);
        node->traces.push_back(i|(Word(j)<<32));
    });
    std::vector<Dual>().swap(node->left->values);
    std::vector<Dual>().swap(node->right->values);
    std::cerr << spec.first << '-' << spec.last << " div " << spec.a << ',' << spec.b << ": "
              << join.total << " matches; kept " << node->values.size() << '\n';
    return node;
}

using Mask = std::vector<unsigned char>;

void trace(const Node& node,unsigned index,const std::array<Dual,width>& weights,
           const std::vector<unsigned>& shuffled,const std::array<unsigned,width>& labels,
           Mask& mask,Dual& value) {
    const Word code=node.traces[index];
    if (node.spec.left<0) {
        Word rest=code;
        while (rest) {
            const auto offset=shuffled[node.spec.first+std::countr_zero(rest)];
            const unsigned bit=labels[offset];
            mask[bit/8]|=1U<<(bit%8);
            value=value+weights[offset];
            rest&=rest-1;
        }
    } else {
        trace(*node.left,unsigned(code),weights,shuffled,labels,mask,value);
        trace(*node.right,code>>32,weights,shuffled,labels,mask,value);
    }
}

Wide decimal(const std::string& value) {
    Wide result=0;
    for (const char digit : value) {
        if (digit<'0' || digit>'9' || result>(~Wide(0)-(digit-'0'))/10)
            throw std::runtime_error("invalid unsigned decimal argument");
        result=10*result+(digit-'0');
    }
    if (value.empty()) throw std::runtime_error("missing decimal argument");
    return result;
}

unsigned bounded(const std::string& value, unsigned limit) {
    const auto number=decimal(value);
    if (number>=limit) throw std::runtime_error("argument is out of range");
    return number;
}
}

int main(int argc,char** argv) {
    try {
        if (argc<4) throw std::runtime_error("pass plan file, cap exponent, seed, optional mask file and options");
        Catalogue catalogue;
        std::string mask_path;
        int arg=4;
        if (arg<argc && std::string(argv[arg]).find("--")!=0) mask_path=argv[arg++];
        const auto next=[&]() {
            if (arg==argc) throw std::runtime_error("missing option value");
            return std::string(argv[arg++]);
        };
        while (arg<argc) {
            const auto option=next();
            if (option=="--width") catalogue.terms=bounded(next(),width+1);
            else if (option=="--constant-class") catalogue.constant_class=decimal(next());
            else if (option=="--derivative-class") catalogue.derivative_class=decimal(next());
            else if (option=="--parameter-origin") catalogue.origin=decimal(next());
            else if (option=="--parameter-digits") catalogue.parameter_digits=bounded(next(),11);
            else if (option=="--target-row") catalogue.row=bounded(next(),powp[3]);
            else if (option=="--target-output") {
                catalogue.parameter=bounded(next(),p);
                catalogue.digit=bounded(next(),p);
            } else throw std::runtime_error("unknown option: "+option);
        }
        if (catalogue.terms%p || catalogue.terms<6*p || catalogue.terms>11*p)
            throw std::runtime_error("width must be 41 times an integer from 6 to 11");
        if (catalogue.parameter_digits>=catalogue.depth() || catalogue.origin>=powp[catalogue.parameter_digits])
            throw std::runtime_error("parameter origin must belong to the specified progression period");
        if (catalogue.parameter>=0 && catalogue.row<0)
            throw std::runtime_error("target an output in a specified row");
        std::ifstream in(argv[1]);
        std::vector<Plan> plan;
        Plan n;
        while (in>>n.first>>n.last>>n.a>>n.b>>n.left>>n.right) plan.push_back(n);
        if (!in.eof()) throw std::runtime_error("bad plan");
        verify_plan(plan,catalogue);
        unsigned capbits=bounded(argv[2],index_bits);
        unsigned cap=1U<<capbits;
        auto sites=affine_primary_sites(catalogue.terms);
        std::array<unsigned,width> labels{};
        for (unsigned j=0;j<sites.size();++j) labels[sites[j]]=j;
        auto weights=weights_at_base(catalogue);
        std::mt19937_64 rng(std::stoull(argv[3]));
        for (auto lo=sites.begin();lo!=sites.end();) {
            auto hi=lo+1;
            while (hi!=sites.end() && *hi/p==*lo/p) ++hi;
            std::shuffle(lo,hi,rng);
            lo=hi;
        }
        auto root=plan.back();
        auto left=make_node(root.left,plan,weights,sites,cap,rng);
        auto right=make_node(root.right,plan,weights,sites,cap,rng);
        const Wide target_a=catalogue.constant_class+
            (catalogue.row<0 ? 0 : Wide(catalogue.row)*powp[root.a]);
        if (catalogue.row>=0) root.a+=3;
        Join join(*left,*right,root,sites,target_a,catalogue.derivative_class);
        std::cerr << "root " << join.total << " matches\n";
        std::ofstream masks;
        if (!mask_path.empty()) {
            masks.open(mask_path,std::ios::binary);
            if (!masks) throw std::runtime_error("cannot open mask file");
        }
        std::ios::sync_with_stdio(false);
        join.choose(join.total,rng,[&](unsigned i,unsigned j) {
            const auto pair=left->values[i]+right->values[j];
            if (a_mod(pair,root.a)!=target_a ||
                pair.derivative()%powp[root.b]!=catalogue.derivative_class)
                throw std::runtime_error("invalid root match");
            const unsigned x=(a_mod(pair,catalogue.depth()+12)-catalogue.constant_class)/powp[catalogue.a_cut()];
            const Wide derivative=pair.derivative()%powp[catalogue.depth()]-catalogue.derivative_class;
            const unsigned y=(derivative/powp[catalogue.b_cut()]*powp[catalogue.slope_scale()])%upper;
            if (catalogue.parameter>=0 && (x/powp[3]+catalogue.parameter*(y/powp[3]))%p!=catalogue.digit)
                return;
            if (!mask_path.empty()) {
                Mask mask((catalogue.count()+7)/8);
                Dual reconstructed;
                trace(*left,i,weights,sites,labels,mask,reconstructed);
                trace(*right,j,weights,sites,labels,mask,reconstructed);
                if (reconstructed.a_low!=pair.a_low || reconstructed.high!=pair.high || reconstructed.b_low!=pair.b_low)
                    throw std::runtime_error("joint mask reconstruction mismatch");
                masks.write(reinterpret_cast<const char*>(mask.data()),mask.size());
            }
            std::cout.write(reinterpret_cast<const char*>(&x),sizeof(x));
            std::cout.write(reinterpret_cast<const char*>(&y),sizeof(y));
        });
        if (!std::cout || (!mask_path.empty() && !masks)) throw std::runtime_error("failed to write catalogue");
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

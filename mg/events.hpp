#pragma once
#include "bam.hpp"
#include <cstdio>
#include <optional>

namespace ends {
// 只在原规则完成三位小数舍入后压缩最终值。有效值为 0..1000 个千分点。
using Usage = std::uint16_t;
constexpr Usage absent = 1001;
inline Usage encode(double value) {
    return std::isnan(value) ? absent : Usage(std::nearbyint(value*1000.));
}

struct FirstExon {
    string name, peaks;
    Region span;
    bool plus;
    vector<int> points;
    int end() const { return plus ? span.hi : span.lo; }
};

struct Gene { string chrom, name; };
struct Intron {
    int gene, rank;
    bool plus;
    Region span, exon;
};
struct Hit {
    int intron;
    int skip; // -1 表示 Composite
    Region body;
    double abundance;
};

inline std::optional<Hit> detect(const Intron& intron, int id, Evidence& ev) {
    auto& v = ev.depth;
    if (*std::max_element(v.begin(),v.end())<=20) return {};
    int lo = intron.span.lo, hi = intron.span.hi;
    bool plus = intron.plus;
    const auto& starts = plus ? ev.left : ev.right;
    const auto& stops = plus ? ev.right : ev.left;
    int ss=0, max_skip=0;
    for (auto [k,n]:starts.count)
        if (std::abs(k-lo)<10 || std::abs(k-hi)<10) ss=std::max(ss,n);
    if (!ss) ss=100;
    for (auto [k,n]:stops.count)
        if (lo+100<k && k<hi-100) max_skip=std::max(max_skip,n);
    int skip=-1, offset=0;
    if (max_skip>ss/5. || max_skip>10) {
        for (int k:stops.order) if (stops.count.at(k)==max_skip) { skip=k; break; }
        offset = plus ? skip-lo : hi-skip;
        // 窗口外同票端点可产生负切片，按 Python 的切片规则取覆盖。
        if (offset<0) offset=std::max(0,int(v.size())+offset);
        if (plus) lo=skip;
        else hi=skip;
    }
    int n=int(v.size())-offset;
    if (n<=200) return {};
    if (!plus) std::reverse(v.begin(),v.end());
    const auto* x=v.data()+offset;
    Split fit=ipa_split(x,n);
    bool pass=false;
    Hit hit{id,skip,{},0};
    if (fit.ratio<.5) {
        int k=fit.point;
        double abundance=mean(x,k);
        if (fraction(x,k,abundance/2)>.5 && fraction(x+k,n-k,abundance/2)<.2) {
            int point = plus ? lo+k : hi-k;
            pass = intron.exon.size()>0;
            for (auto [key,count]:starts.count)
                if (std::abs(key-point)<50 && lo+50<key && key<hi-50 && count>abundance/2)
                    pass=false;
            hit.body={intron.span.chrom,plus?lo:point,plus?point:hi};
            hit.abundance=abundance;
        }
    }
    if (!plus) std::reverse(v.begin(),v.end());
    if (pass) return hit;
    return {};
}

struct Discovery {
    vector<Hit> hits;
    struct Row { int id; vector<Depth> data; };
    vector<Row> rows;
};

inline Discovery discover(const Plan& plan, const vector<Intron>& introns, const string& path) {
    Discovery result;
    if (plan.targets.empty()) return result;
    Bam bam(path);
    bam.scan(plan,[&](auto first,auto last,Evidence& ev){
        if (ev.depth.empty()) return;
        for (auto it=first; it!=last; ++it) {
            if (it->use==TSS) {
                result.rows.push_back({it->id,{}});
                if (it+1==last) result.rows.back().data=std::move(ev.depth);
                else result.rows.back().data=ev.depth;
            } else {
                auto hit=detect(introns[it->id],it->id,ev);
                if (hit) result.hits.push_back(std::move(*hit));
            }
        }
    });
    auto& hits=result.hits;
    if (hits.empty()) return result;
    // 只给通过区间判定的候选查外显子。相同外显子在同一样本中只读、取深度一次。
    Plan exons;
    for (int i=0; i<int(hits.size()); ++i) exons.add(introns[hits[i].intron].exon,EXON,i);
    exons.prepare();
    vector<double> upstream(hits.size());
    bam.scan(exons,[&](auto first,auto last,Evidence& ev){
        if (ev.depth.empty()) return;
        double d=round3(highest_mean(ev.depth.data(),ev.depth.size(),30));
        for (;first!=last;++first) upstream[first->id]=d;
    });
    int kept=0;
    for (int i=0; i<int(hits.size()); ++i)
        if (round3(hits[i].abundance/upstream[i])<1) {
            if (kept!=i) hits[kept]=std::move(hits[i]);
            ++kept;
        }
    hits.resize(kept);
    std::sort(hits.begin(),hits.end(),[](const Hit& a,const Hit& b){return a.intron<b.intron;});
    return result;
}

inline Plan quant_plan(const vector<Hit>& events, const vector<Intron>& introns) {
    Plan p;
    for (int i=0; i<int(events.size()); ++i) {
        const auto& h=events[i];
        p.add(introns[h.intron].exon,EXON,i);
        if (h.skip<0) p.add(h.body,BODY,i);
        else p.add({h.body.chrom,h.skip-10,h.skip+10},JUNCTION,i);
    }
    p.prepare();
    return p;
}

inline vector<double> quantify(const Plan& plan, const vector<Hit>& events,
                               const vector<Intron>& introns, const string& path) {
    vector<double> exon(events.size()), abundance(events.size());
    for (size_t i=0; i<events.size(); ++i) if (events[i].skip>=0) abundance[i]=.1;
    Bam bam(path);
    bam.scan(plan,[&](auto first,auto last,Evidence& ev){
        // nth_element 会打乱顺序；同一窗口的均值、覆盖比例先计算。
        int n=ev.depth.size();
        double body=0, top=0;
        if (n && std::any_of(first,last,[](auto& q){return q.use==BODY;})) {
            body=mean(ev.depth.data(),n);
            if (fraction(ev.depth.data(),n,body/3)<.8) body=0;
        }
        if (n && std::any_of(first,last,[](auto& q){return q.use==EXON;}))
            top=round3(highest_mean(ev.depth.data(),n,30));
        for (;first!=last;++first) {
            int i=first->id;
            if (first->use==EXON) exon[i]=top;
            else if (first->use==BODY) abundance[i]=body;
            else {
                const auto& h=events[i];
                int count=(introns[h.intron].plus ? ev.right : ev.left).near(h.skip);
                if (count) abundance[i]=count;
            }
        }
    });
    for (size_t i=0;i<events.size();++i) abundance[i]=ipui(abundance[i],exon[i]);
    return abundance;
}

// 只存相邻深度的变化。全零行无须记录，合计仍以全部样本为分母。
// 顺序写入及回读一次，避免每个事件反复打开所有 BAM，或同时驻留整块人群深度矩阵。
class TssStore {
    const vector<FirstExon>& sites;
    vector<vector<Sum>> sums;
    std::unique_ptr<FILE,decltype(&std::fclose)> file{nullptr,std::fclose};
    vector<std::uint8_t> changes;

    void pack(std::uint32_t x) {
        while (x>=128) { changes.push_back((x&127)|128); x>>=7; }
        changes.push_back(x);
    }
    static std::uint32_t unpack(const std::uint8_t*& p) {
        std::uint32_t x=0;
        for (int shift=0;;shift+=7) {
            std::uint8_t b=*p++;
            x|=std::uint32_t(b&127)<<shift;
            if (b<128) return x;
        }
    }
    struct Header { int individual, id; std::uint32_t bytes; };
    std::uint64_t records=0;

public:
    vector<Tss> sites_fit;
    vector<vector<Usage>> values;
    std::uint64_t bytes=0;
    explicit TssStore(const vector<FirstExon>& sites):sites(sites),sums(sites.size()),
        sites_fit(sites.size()),values(sites.size()) {}

    void append(int individual, Discovery::Row& row) {
        if (!file) {
            file.reset(std::tmpfile());
            if (!file) throw std::runtime_error("无法创建 DATTSS 暂存文件");
        }
        auto& x=row.data;
        if (sites[row.id].plus) std::reverse(x.begin(),x.end());
        auto& sum=sums[row.id];
        if (sum.empty()) sum.resize(x.size());
        changes.clear();
        int prev=0, pos=0;
        for (int i=0; i<int(x.size()); ++i) {
            sum[i]+=x[i];
            if (x[i]!=prev) {
                pack(i-pos);
                pack(x[i]);
                prev=x[i]; pos=i;
            }
        }
        Header header{individual,row.id,std::uint32_t(changes.size())};
        if (std::fwrite(&header,sizeof header,1,file.get())!=1 ||
            std::fwrite(changes.data(),1,changes.size(),file.get())!=changes.size())
            throw std::runtime_error("DATTSS 暂存写入失败");
        ++records; bytes+=sizeof header+changes.size();
    }

    void finish(int people) {
        for (size_t i=0; i<sites.size(); ++i) {
            auto& s=sums[i];
            if (s.empty() || *std::max_element(s.begin(),s.end())<=Sum(30)*people) continue;
            auto& f=sites_fit[i];
            f=proximal(s,sites[i].points);
            if (f.best.ratio<.5) values[i].resize(people,absent);
        }
        sums.clear();
        if (!records) return;
        if (std::fflush(file.get()) || std::fseek(file.get(),0,SEEK_SET))
            throw std::runtime_error("DATTSS 暂存定位失败");
        vector<Depth> x;
        for (std::uint64_t j=0;j<records;++j) {
            Header h;
            if (std::fread(&h,sizeof h,1,file.get())!=1)
                throw std::runtime_error("DATTSS 暂存头读取失败");
            changes.resize(h.bytes);
            if (std::fread(changes.data(),1,h.bytes,file.get())!=h.bytes)
                throw std::runtime_error("DATTSS 暂存深度读取失败");
            if (values[h.id].empty()) continue;
            auto f=sites_fit[h.id];
            x.resize(f.length);
            const std::uint8_t *p=changes.data(), *end=p+h.bytes;
            int pos=0;
            Depth v=0;
            while (p<end && pos<f.length) {
                int next=std::min(f.length,pos+int(unpack(p)));
                std::fill(x.begin()+pos,x.begin()+next,v);
                v=unpack(p); pos=next;
            }
            std::fill(x.begin()+pos,x.end(),v);
            values[h.id][h.individual]=encode(distal(x.data(),f.length,f.best.point));
        }
        file.reset();
    }
};
} // namespace ends

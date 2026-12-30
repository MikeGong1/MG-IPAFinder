#pragma once
#include "events.hpp"
#include <charconv>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string_view>

namespace ends {
namespace fs = std::filesystem;
using std::string_view;
struct Options {
    fs::path manifest, bamlist, dt, ipa, out;
    int shard=0, shards=400, batch=1, threads=1;
    bool dtui=false, ipui=false;
    bool author() const { return !bamlist.empty(); }
    bool selected(int i) const {
        int part=i%shards;
        return part>=shard && part<shard+batch;
    }
    bool accept(const string& chrom) const {
        static const std::set<string> names=[]{
            std::set<string> s{"chrX"};
            for (int i=1;i<=22;++i) s.insert("chr"+std::to_string(i));
            return s;
        }();
        return author() || names.count(chrom);
    }
};

inline std::ifstream open_input(const fs::path& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("无法打开 "+path.string());
    f.exceptions(std::ios::badbit);
    return f;
}

inline string_view take(string_view& s, char sep) {
    auto end=s.find(sep);
    auto field=s.substr(0,end);
    s.remove_prefix(end==s.npos ? s.size() : end+1);
    return field;
}

inline string_view field(string_view& s) {
    while (!s.empty() && static_cast<unsigned char>(s.front())<=' ') s.remove_prefix(1);
    if (s.empty()) throw std::runtime_error("注释列缺失");
    size_t n=0;
    while (n<s.size() && static_cast<unsigned char>(s[n])>' ') ++n;
    auto val=s.substr(0,n);
    s.remove_prefix(n);
    return val;
}

inline int number(string_view s) {
    int n;
    auto [p,e]=std::from_chars(s.data(),s.data()+s.size(),n);
    if (e!=std::errc() || p!=s.data()+s.size()) throw std::runtime_error("无效整数 "+string(s));
    return n;
}

inline Region region(string_view s) {
    string chrom(take(s,':'));
    int lo=number(take(s,'-'));
    return {chrom,lo,number(s)};
}

struct Sample { string id, path; };

inline vector<Sample> samples(const Options& o) {
    vector<Sample> people;
    string line;
    if (o.author()) {
        auto f=open_input(o.bamlist);
        std::getline(f,line);
        if (!line.empty() && line.back()=='\r') line.pop_back();
        string_view paths(line);
        while (!paths.empty()) {
            string p(take(paths,','));
            people.push_back({fs::path(p).filename().string(),p});
        }
    } else {
        auto f=open_input(o.manifest);
        auto row=[&]{
            if (!std::getline(f,line)) return vector<string>{};
            if (!line.empty() && line.back()=='\r') line.pop_back();
            vector<string> fields;
            string_view text(line);
            while (!text.empty()) fields.emplace_back(take(text,'\t'));
            return fields;
        };
        auto h=row();
        auto col=[&](const char* key){return std::find(h.begin(),h.end(),key)-h.begin();};
        auto id=col("sample_id"), bam=col("bam_path");
        std::set<string> seen;
        while (f.peek()!=EOF) {
            auto v=row();
            if (v.empty()) continue;
            if (v.size()<=size_t(std::max(id,bam)) || !seen.insert(v[id]).second)
                throw std::runtime_error("请检查名册列 sample_id、bam_path 及样本唯一性");
            people.push_back({v[id],v[bam]});
        }
    }
    if (people.empty())
        throw std::runtime_error("名册人数与入口不符");
    return people;
}

inline vector<FirstExon> read_dt(const Options& o) {
    auto f=open_input(o.dt);
    vector<FirstExon> sites;
    string line;
    int i=0;
    while (std::getline(f,line)) {
        string_view s(line);
        string name(field(s));
        auto r=region(field(s));
        if (!o.accept(r.chrom) || !o.selected(i++)) continue;
        bool plus=field(s)=="+";
        string_view peaks=field(s);
        FirstExon site{name,string(peaks),r,plus,{}};
        while (!peaks.empty())
            site.points.push_back(std::abs(number(take(peaks,'_'))-site.end()));
        sites.push_back(std::move(site));
    }
    return sites;
}

// 分片只需要全部基因键的排序，不需要在每个进程里保留全基因组的特征记录。
inline vector<Intron> read_ipa(const Options& o, vector<Gene>& genes) {
    using Key=std::pair<string,string>;
    struct Feature { Region r; int rank, flank; bool plus, eligible; };
    std::map<Key,int> keys;
    vector<vector<Feature>> annotations;
    auto f=open_input(o.ipa);
    string line;
    size_t qualified=0;
    for (int pass=0;pass<2;++pass) {
        auto current=keys.end();
        while (std::getline(f,line)) {
            string_view s(line);
            auto label=field(s);
            take(label,':');
            auto symbol=take(label,'|');
            auto kind=field(s), rank=field(s), loc=field(s);
            string_view iv=loc;
            string chrom(take(iv,':'));
            if (!o.accept(chrom)) continue;
            // 同一基因通常占连续多行；重新出现时仍查全局字典。
            if (current==keys.end() || current->first.second!=symbol ||
                (!o.author() && current->first.first!=chrom)) {
                Key key{o.author() ? "" : chrom,string(symbol)};
                if (!pass) {
                    auto [it,fresh]=keys.emplace(std::move(key),-1);
                    current=it;
                    if (fresh && o.author()) {
                        it->second=genes.size();
                        genes.push_back({chrom,it->first.second});
                    }
                } else {
                    current=keys.find(key);
                    if (current==keys.end()) throw std::runtime_error("两次读取注释不一致");
                }
            }
            if (!pass) continue;
            int g=current->second;
            if (g<0) continue;
            auto span=take(iv,':');
            int lo=number(take(span,'-')), hi=number(span);
            int len=number(field(s));
            auto left=field(s), right=field(s);
            bool plus=iv=="+";
            annotations[g].push_back({{chrom,lo,hi},number(rank),number(plus?left:right),plus,
                                      kind=="intron" && len>250});
            qualified+=annotations[g].back().eligible;
        }
        if (!pass) {
            if (!o.author()) {
                int i=0;
                for (auto& [k,g]:keys) if (o.selected(i++)) {
                    g=genes.size(); genes.push_back({k.first,k.second});
                }
            }
            annotations.resize(genes.size());
            f.clear();
            f.seekg(0);
        }
    }
    keys.clear();
    vector<Intron> introns;
    introns.reserve(qualified);
    for (int g=0;g<int(genes.size());++g) {
        auto& features=annotations[g];
        // 作者按所有特征的 rank 匹配，恰有一项才取作邻接外显子。
        std::unordered_map<int,const Feature*> ranks;
        for (auto& a:features)
            if (!ranks.emplace(a.rank,&a).second) ranks[a.rank]=nullptr;
        for (auto& a:features) if (a.eligible) {
            auto e=ranks.find(a.flank);
            Region exon=(e!=ranks.end() && e->second) ? e->second->r : Region{};
            introns.push_back({g,a.rank,a.plus,a.r,std::move(exon)});
        }
    }
    return introns;
}
} // namespace ends

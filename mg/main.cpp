#include "input.hpp"
#include <array>
#include <condition_variable>
#include <fcntl.h>
#include <iostream>
#include <mutex>
#include <thread>
#include <unistd.h>
#include <zlib.h>

namespace ends {
constexpr auto usage = R"(rna-ends DTUI|IPUI|both --out 新输出目录 [--threads 1]
    或 --samples 名册.tsv [--dt 首外显子注释] [--ipa 基因注释] [--shard 0 --shards 1]
    或 --bam-list 逗号分隔路径文件 [--dt 首外显子注释] [--ipa 基因注释]
)";

Options parse(int argc, char** argv) {
    Options o;
    if (argc<2) throw std::runtime_error(usage);
    string mode=argv[1];
    o.dtui=mode=="DTUI" || mode=="both";
    o.ipui=mode=="IPUI" || mode=="both";
    bool set_shards=false;
    for (int i=2;i<argc;i+=2) {
        if (i+1>=argc) throw std::runtime_error(usage);
        string key=argv[i], v=argv[i+1];
        if (key=="--out") o.out=v;
        else if (key=="--samples") o.manifest=v;
        else if (key=="--bam-list") o.bamlist=v;
        else if (key=="--dt") o.dt=v;
        else if (key=="--ipa") o.ipa=v;
        else if (key=="--shard") o.shard=number(v);
        else if (key=="--shards") { o.shards=number(v); set_shards=true; }
        else if (key=="--batch") o.batch=number(v);
        else if (key=="--threads") o.threads=number(v);
        else throw std::runtime_error(usage);
    }
    if ((!o.ipui && !o.dtui) || o.out.empty() || o.threads<1 ||
        int(!o.manifest.empty())+int(o.author())!=1)
        throw std::runtime_error(usage);
    if (!set_shards) o.shards=1;
    if ((o.dtui && o.dt.empty()) || (o.ipui && o.ipa.empty()) ||
        o.shard<0 || o.shard>=o.shards || o.batch<1 || o.batch>o.shards-o.shard || (o.author() && o.shards!=1))
        throw std::runtime_error(usage);
    return o;
}

// 在途结果最多为线程数。归并严格按名册顺序，异常传回主线程后退出。
template<class Compute, class Save>
void ordered(int n, int threads, Compute compute, Save save) {
    if (threads==1) {
        for (int i=0;i<n;++i) save(i,compute(i));
        return;
    }
    std::mutex mutex;
    std::condition_variable ready;
    std::exception_ptr error;
    int next=0, write=0;
    auto worker=[&]{
        try {
            for (;;) {
                std::unique_lock<std::mutex> lock(mutex);
                if (next==n || error) return;
                int i=next++;
                lock.unlock();
                auto result=compute(i);
                lock.lock();
                ready.wait(lock,[&]{return i==write || error;});
                if (error) return;
                save(i,std::move(result));
                ++write;
                ready.notify_all();
            }
        } catch (...) {
            std::lock_guard<std::mutex> lock(mutex);
            if (!error) error=std::current_exception();
            ready.notify_all();
        }
    };
    vector<std::thread> pool;
    for (int i=1;i<std::min(n,threads);++i) pool.emplace_back(worker);
    worker();
    for (auto& t:pool) t.join();
    if (error) std::rethrow_exception(error);
}

string fmt(double d) {
    if (std::isnan(d)) return "None";
    char buf[64];
    auto r=std::to_chars(buf,buf+sizeof buf,d,std::chars_format::general);
    string s(buf,r.ptr);
    if (s.find_first_of(".e")==string::npos) s+=".0";
    return s;
}

const string& format_usage(Usage code) {
    static const auto labels=[] {
        std::array<string,absent+1> result;
        for (int i=0;i<absent;++i) result[i]="\t"+fmt(i/1000.);
        result[absent]="\tNone";
        return result;
    }();
    return labels[code];
}

class Output {
    gzFile handle=nullptr;
public:
    explicit Output(const fs::path& path) {
        fs::create_directories(path.parent_path());
        int fd=::open(path.c_str(),O_WRONLY|O_CREAT|O_EXCL,0600);
        if (fd<0) throw std::runtime_error("无法新建文件或目标已存在 "+path.string());
        handle=gzdopen(fd,path.extension()==".gz"?"wb9":"wbT");
        if (!handle) { ::close(fd); throw std::runtime_error("无法写入 "+path.string()); }
    }
    ~Output() { if (handle) gzclose(handle); }
    void line(string text) {
        text+='\n';
        if (gzwrite(handle,text.data(),text.size())!=int(text.size()))
            throw std::runtime_error("输出写入失败");
    }
    void close() {
        if (gzclose(std::exchange(handle,nullptr))!=Z_OK) throw std::runtime_error("输出关闭失败");
    }
};

void output(const Options& o, int part_id, const vector<Sample>& people, const vector<FirstExon>& dt,
            const TssStore& store, const vector<Gene>& genes, const vector<Intron>& introns,
            const vector<Hit>& events, const vector<vector<Usage>>& values) {
    auto path=[&](string kind,string part) {
        if (o.author()) return o.out/(kind+".tsv");
        return o.out/kind/(std::to_string(o.shard+part_id)+"."+part+".tsv.gz");
    };
    if (o.dtui) {
        Output out(path("DTUI","matrix"));
        std::unique_ptr<Output> audit;
        if (!o.author()) audit=std::make_unique<Output>(path("DTUI","audit"));
        string header=o.author() ? "genename\tfirst_exon_region\tproximal_TSS\tMSE_ratio"
                                 : "gene\tinterval\tstrand\tproximal\tmse_ratio";
        for (auto& p:people) header+="\t"+p.id;
        out.line(header);
        for (size_t i=part_id;i<dt.size();i+=o.batch) {
            const auto& d=dt[i];
            auto f=store.sites_fit[i];
            string strand=d.plus?"+":"-";
            string prefix=d.name+"\t"+d.span.text()+"\t"+strand+"\t";
            bool reported=!store.values[i].empty();
            if (audit) audit->line(prefix+d.peaks+"\t"+(reported?"reported":f.length>=0?"no_proximal_site":"low_coverage"));
            if (!reported) continue;
            int pos=d.end()+(d.plus?-1:1)*f.best.point;
            if (o.author()) {
                auto span=d.span;
                if (d.plus) span.lo=span.hi-f.length;
                else span.hi=span.lo+f.length;
                prefix=d.name+"\t"+span.text()+":"+strand+"\t"+span.chrom+":";
            }
            string line=prefix+std::to_string(pos)+"\t"+fmt(f.best.ratio);
            for (auto v:store.values[i]) line+=format_usage(v);
            out.line(line);
        }
        out.close();
        if (audit) audit->close();
    }
    if (o.ipui) {
        Output out(path("IPUI","matrix"));
        string header=o.author() ? "Genename\tIntron\tStrand\tIPAtype\tIPA_region\texon_region"
                                 : "gene\tintron\tstrand\ttype\tIPA_region\texon_region";
        for (auto& s:people) header+="\t"+(o.author()?s.path:s.id);
        out.line(header);
        vector<int> counts(genes.size());
        for (size_t i=0;i<events.size();++i) {
            const auto& h=events[i];
            const auto& a=introns[h.intron];
            if (a.gene%o.batch!=part_id) continue;
            ++counts[a.gene];
            string kind=h.skip<0?"Composite":"Skipped_"+std::to_string(h.skip);
            string line=genes[a.gene].name+"\tintron_"+std::to_string(a.rank)+"\t"+
                        (a.plus?"+":"-")+"\t"+kind+"\t"+h.body.text()+"\t"+a.exon.text();
            for (auto v:values[i]) line+=format_usage(v);
            out.line(line);
        }
        out.close();
        if (!o.author()) {
            Output audit(path("IPUI","audit"));
            for (size_t i=part_id;i<genes.size();i+=o.batch)
                audit.line(genes[i].chrom+"\t"+genes[i].name+"\t"+std::to_string(people.size())+
                           "\t"+std::to_string(counts[i]));
            audit.close();
        }
    }
}

void run(const Options& o) {
    auto people=samples(o);
    vector<Gene> genes;
    vector<FirstExon> dt;
    vector<Intron> introns;
    if (o.dtui) dt=read_dt(o);
    if (o.ipui) introns=read_ipa(o,genes);
    TssStore store(dt);
    vector<Hit> events;
    {
        Plan p;
        p.jobs.reserve(dt.size()+introns.size());
        for (int i=0;i<int(dt.size());++i) p.add(dt[i].span,TSS,i);
        for (int i=0;i<int(introns.size());++i) p.add(introns[i].span,INTRON,i);
        p.prepare();
        std::set<std::tuple<int,int,int>> seen;
        ordered(people.size(),o.threads,[&](int i){return discover(p,introns,people[i].path);},
            [&](int i,Discovery d) {
                for (auto& row:d.rows) store.append(i,row);
                for (auto& h:d.hits) {
                    const auto& a=introns[h.intron];
                    if (seen.emplace(a.gene,a.rank,h.skip).second) events.push_back(std::move(h));
                }
            });
        std::cerr<<"samples="<<people.size()<<" DTUI="<<dt.size()<<" genes="<<genes.size()
                 <<" introns="<<introns.size()<<" windows="<<p.windows
                 <<" IPUI="<<events.size()<<" scratch_bytes="<<store.bytes<<"\n";
    }
    store.finish(people.size());
    vector<vector<Usage>> values(events.size(),vector<Usage>(people.size()));
    if (!events.empty()) {
        // 冻结版按染色体和基因分组；独立版按全局首次检出顺序。
        if (!o.author()) std::stable_sort(events.begin(),events.end(),[&](const Hit& a,const Hit& b){
            return introns[a.intron].gene<introns[b.intron].gene;
        });
        auto p=quant_plan(events,introns);
        ordered(people.size(),o.threads,[&](int i){return quantify(p,events,introns,people[i].path);},
            [&](int i,const vector<double>& vals) {
                for (size_t j=0;j<events.size();++j) values[j][i]=encode(vals[j]);
            });
    }
    // 连续分片共用一次读取；恢复原来的各个文件、行和样本次序。
    for (int i=0;i<o.batch;++i) output(o,i,people,dt,store,genes,introns,events,values);
}
} // namespace ends

int main(int argc,char** argv) {
    if (argc==2 && std::string(argv[1])=="--help") { std::cout<<ends::usage; return 0; }
    try { ends::run(ends::parse(argc,argv)); }
    catch (const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
}

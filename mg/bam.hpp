#pragma once
#include "stats.hpp"
#include <htslib/sam.h>
#include <htslib/bgzf.h>
#include <htslib/hts_endian.h>
#include <cstdlib>
#include <memory>
#include <iterator>
#include <string>
#include <tuple>
#include <unordered_map>

namespace ends {
using std::string;
using std::vector;

struct Region {
    string chrom;
    int lo = 0, hi = 0;
    int size() const { return hi-lo; }
    string text() const { return chrom+":"+std::to_string(lo)+"-"+std::to_string(hi); }
    auto key() const { return std::tie(chrom,lo,hi); }
};

enum Use { TSS, INTRON, EXON, BODY, JUNCTION };

struct Query {
    Region span;
    Use use;
    int id;
};

// Get_max_skip 先在内区找最大计数，再在整个字典中取首个同计数位置。
// 因此不仅要保留窗口外的 N，还要保留首次出现顺序。
struct Counts {
    std::unordered_map<int,int> count;
    vector<int> order;
    void add(int pos) {
        auto& n = count[pos];
        if (!n++) order.push_back(pos);
    }
    int near(int pos) const {
        int n = 0;
        for (int k=pos-1; k<=pos+1; ++k) {
            auto it = count.find(k);
            if (it!=count.end()) n = std::max(n,it->second);
        }
        return n;
    }
};

struct Evidence {
    vector<Depth> depth;
    Counts left, right;
    struct Block { int lo,hi; };
    Block pending[20];
    int count=0;

    void update(int lo, int hi) {
        ++depth[lo];
        if (hi<int(depth.size())) --depth[hi];
    }
    void match(int lo, int hi, int len, bool intron_only) {
        if (depth.empty()) {
            // 仅供内含子检测时，20 个 M 块不可能在任一碱基达到 >20。
            // 第 21 块到达时把最初各块一并加入，避免展开低覆盖长区间。
            if (intron_only && count<20) {
                pending[count++]={lo,hi};
                return;
            }
            depth.resize(len);
            for (int i=0;i<count;++i) update(pending[i].lo,pending[i].hi);
        }
        update(lo,hi);
    }
    void finish() {
        std::partial_sum(depth.begin(),depth.end(),depth.begin());
    }
};

struct Target {
    Region span;
    int first, last;
    bool depth = false, skips = false, intron_only = true;
};

struct Plan {
    vector<Query> jobs;
    vector<Target> targets;
    struct Chrom {
        string name;
        int begin, end;
        vector<hts_pair_pos_t> ranges;
    };
    vector<Chrom> chroms;
    int windows=0;
    void add(const Region& r, Use use, int i) { jobs.push_back({r,use,i}); }
    void prepare() {
        targets.reserve(jobs.size());
        std::sort(jobs.begin(),jobs.end(),[](const Query& a,const Query& b){
            return a.span.key()<b.span.key();
        });
        for (int i=0; i<int(jobs.size()); ++i) {
            auto& j = jobs[i];
            if (targets.empty() || j.span.key()!=targets.back().span.key()) {
                if (j.span.lo<1 || j.span.hi<=j.span.lo)
                    throw std::runtime_error("无效 BAM 区间 "+j.span.text());
                targets.push_back({j.span,i,i});
            }
            auto& t = targets.back();
            ++t.last;
            t.depth |= j.use!=JUNCTION;
            t.intron_only &= j.use==INTRON;
            t.skips |= j.use==INTRON || j.use==JUNCTION;
        }
        // HTSeq.fetch(region=...) 的实际窗口是 [lo-1, hi)，计数仍为 [lo, hi)。
        for (int i=0; i<int(targets.size()); ) {
            Region w = targets[i].span;
            if (chroms.empty() || w.chrom!=chroms.back().name)
                chroms.push_back({w.chrom,i,i,{}});
            ++i;
            while (i<int(targets.size()) && targets[i].span.chrom==w.chrom &&
                   targets[i].span.lo-1<=w.hi) {
                w.hi = std::max(w.hi,targets[i++].span.hi);
            }
            chroms.back().ranges.push_back({w.lo-1,w.hi});
            ++windows;
            chroms.back().end = i;
        }
    }
};

// 用 HTSlib 的区域迭代接口只投影所需的坐标、标志和 CIGAR。
// 完整位于一个 BGZF 块内的普通 BAM 记录无需复制序列、质量和标签。
struct Projection {
    bam1_t* rec;
    sam_hdr_t* hdr;
    int refs;
    hts_pos_t stop = 0;
    uint32_t ops[16]{};
    const uint32_t* cigar = nullptr;

    // 不越过块边界，末条也由 HTSlib 更新虚拟偏移并处理 EOF。
    bool decode(BGZF* block, int& size) {
        const int available = block->block_length - block->block_offset;
        if (available <= 36 || block->is_be) return false;
        auto* p = static_cast<const uint8_t*>(block->uncompressed_block) + block->block_offset;
        const uint32_t len = le_to_u32(p);
        if (len < 32 || len >= unsigned(available - 4)) return false;
        p += 4;
        const int name = p[8], n = le_to_u16(p+12);
        const int tid = le_to_i32(p), mate = le_to_i32(p+20), bases = le_to_i32(p+16);
        if (n == 0 || n > int(std::size(ops)) || name == 0 || bases <= 0 || tid < 0 || tid >= refs ||
            mate < -1 || mate >= refs || 32 + name + n*4 + (3LL*bases + 1)/2 > len ||
            p[32+name-1] != 0) return false;
        const uint16_t flag = le_to_u16(p+14);
        // 超长 CIGAR 的 CG 还原、跨块及格式异常记录由原读取器处理。
        const auto* data = p+32+name;
        if (le_to_u32(data) == ((uint32_t(bases)<<BAM_CIGAR_SHIFT) | BAM_CSOFT_CLIP)) return false;
        hts_pos_t span = 0, query = 0;
        for (int j=0; j<n; ++j) {
            const uint32_t word = le_to_u32(data+4*j);
            ops[j] = word;
            const int op = bam_cigar_op(word), length = bam_cigar_oplen(word);
            if (op > BAM_CDIFF) return false;
            if (bam_cigar_type(op)&1) query += length;
            if (bam_cigar_type(op)&2) span += length;
        }
        // 沿用 bam_endpos 对未比对和零参考跨度记录的定义。
        if (flag & BAM_FUNMAP) span = 1;
        else if (query != bases) return false;
        auto& c = rec->core;
        c.tid=tid; c.pos=le_to_i32(p+4); c.flag=flag;
        c.n_cigar=n; c.l_qseq=bases;
        cigar=ops;
        stop=c.pos+std::max<hts_pos_t>(1,span);
        size=int(len)+4;
        block->block_offset += size;
        block->uncompressed_address += size;
        return true;
    }

    static int next(BGZF* b, void* input, void* output, int* tid, hts_pos_t* start, hts_pos_t* end) {
        auto& r = *static_cast<Projection*>(output);
        int size;
        if (!r.decode(b,size)) {
            size=sam_read1(static_cast<htsFile*>(input),r.hdr,r.rec);
            if (size < 0) return size;
            r.cigar=bam_get_cigar(r.rec);
            r.stop=bam_endpos(r.rec);
        }
        *tid=r.rec->core.tid;
        *start=r.rec->core.pos;
        *end=r.stop;
        return size;
    }
};

struct Bam {
    string path;
    std::unique_ptr<htsFile, decltype(&hts_close)> fp{nullptr,hts_close};
    std::unique_ptr<sam_hdr_t, decltype(&sam_hdr_destroy)> hdr{nullptr,sam_hdr_destroy};
    std::unique_ptr<hts_idx_t, decltype(&hts_idx_destroy)> idx{nullptr,hts_idx_destroy};
    std::unique_ptr<bam1_t, decltype(&bam_destroy1)> rec{bam_init1(),bam_destroy1};
    explicit Bam(const string& p):path(p) {
        fp.reset(sam_open(path.c_str(),"rb"));
        if (fp) hdr.reset(sam_hdr_read(fp.get()));
        if (hdr) idx.reset(sam_index_load(fp.get(),path.c_str()));
        if (!idx)
            throw std::runtime_error("无法读取 BAM、头部或索引 "+path);
    }

    // 一个多区间迭代器按 BAM 顺序返回跨多个查询的记录，每条只解码一次。
    // 逐个查询按读段完整跨度分发，再仅对正长度 M 做区间内差分。
    template<class F>
    void scan(const Plan& p, F consume) {
        if (p.targets.empty()) return;
        struct Cursor { int first=0, last=0; };
        vector<Cursor> cursors(sam_hdr_nref(hdr.get()));
        for (auto& ch:p.chroms) {
            int tid = sam_hdr_name2tid(hdr.get(),ch.name.c_str());
            if (tid<0) throw std::runtime_error("BAM 缺失染色体 "+ch.name+" "+path);
            cursors[tid]={ch.begin,ch.end};
        }
        // HTSlib 拥有 reglist 及其 intervals，同一计划在不同样本间只共享只读坐标。
        int count=p.chroms.size();
        auto* list=static_cast<hts_reglist_t*>(std::calloc(count,sizeof(hts_reglist_t)));
        if (!list) throw std::bad_alloc();
        for (int i=0;i<count;++i) {
            const auto& ch=p.chroms[i];
            auto& r=list[i];
            r.reg=ch.name.c_str();
            r.count=ch.ranges.size();
            r.min_beg=ch.ranges.front().beg;
            r.max_end=ch.ranges.back().end;
            r.intervals=static_cast<hts_pair_pos_t*>(std::malloc(r.count*sizeof(hts_pair_pos_t)));
            if (!r.intervals) {
                hts_reglist_free(list,count);
                throw std::bad_alloc();
            }
            std::copy(ch.ranges.begin(),ch.ranges.end(),r.intervals);
        }
        const bool project = hts_get_format(fp.get())->format==bam;
        auto name2id = [](void* h, const char* s){ return sam_hdr_name2tid(static_cast<sam_hdr_t*>(h),s); };
        auto seek = [](void* f,int64_t pos,int how){ return int(bgzf_seek(static_cast<BGZF*>(f),pos,how)); };
        auto tell = [](void* f){ return int64_t(bgzf_tell(static_cast<BGZF*>(f))); };
        std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> it(
            project ? hts_itr_regions(idx.get(),list,count,name2id,hdr.get(),hts_itr_multi_bam,
                                      Projection::next,seek,tell)
                    : sam_itr_regions(idx.get(),hdr.get(),list,count),hts_itr_destroy);
        if (!it) throw std::runtime_error("无法创建 BAM 区间迭代器 "+path);

        vector<std::unique_ptr<Evidence>> active(p.targets.size());
        auto finish = [&](int i) {
            if (!active[i]) return;
            auto& t = p.targets[i];
            auto& ev = *active[i];
            ev.finish();
            consume(p.jobs.begin()+t.first,p.jobs.begin()+t.last,ev);
            active[i].reset();
        };
        auto* r = rec.get();
        int status, previous = -1;
        Projection view{r,hdr.get(),sam_hdr_nref(hdr.get())};
        while ((status=project ? hts_itr_multi_next(fp.get(),it.get(),&view)
                               : sam_itr_next(fp.get(),it.get(),r))>=0) {
            if (r->core.flag & BAM_FUNMAP) continue;
            int tid = r->core.tid;
            if (tid!=previous) {
                if (previous>=0) {
                    auto& old = cursors[previous];
                    while (old.first<old.last) finish(old.first++);
                }
                previous=tid;
            }
            auto& c = cursors[tid];
            if (!r->core.l_qseq || !r->core.n_cigar)
                throw std::runtime_error("HTSeq 需要序列和 CIGAR "+path);
            const auto* cigar = project ? view.cigar : bam_get_cigar(r);
            bool simple = r->core.n_cigar==1 && bam_cigar_op(*cigar)==BAM_CMATCH;
            int start = r->core.pos, end = project ? view.stop : bam_endpos(r);
            while (c.first<c.last && p.targets[c.first].span.hi<=start) finish(c.first++);
            for (int i=c.first; i<c.last; ++i) {
                auto& t = p.targets[i];
                const auto& s = t.span;
                if (s.lo-1>=end) break;
                if (s.hi<=start) continue;
                auto& ptr = active[i];
                if (!ptr) ptr=std::make_unique<Evidence>();
                auto& e = *ptr;
                if (simple) {
                    if (t.depth && end>s.lo && end>start)
                        e.match(std::max(start,s.lo)-s.lo,std::min(end,s.hi)-s.lo,
                                s.size(),t.intron_only);
                    continue;
                }
                int pos = start;
                for (unsigned j=0; j<r->core.n_cigar; ++j) {
                    int op = bam_cigar_op(cigar[j]), len = bam_cigar_oplen(cigar[j]);
                    if (op>BAM_CDIFF) throw std::runtime_error("不支持的 CIGAR 操作 "+path);
                    if (!len || !(bam_cigar_type(op)&2)) continue;
                    int next = pos+len;
                    if (op==BAM_CMATCH && t.depth && pos<s.hi && next>s.lo) {
                        e.match(std::max(pos,s.lo)-s.lo,std::min(next,s.hi)-s.lo,
                                s.size(),t.intron_only);
                    } else if (op==BAM_CREF_SKIP && t.skips) {
                        e.left.add(pos);
                        e.right.add(next);
                    }
                    pos=next;
                }
            }
        }
        if (status < -1) throw std::runtime_error("BAM 区间解码失败 "+path);
        if (previous>=0) {
            auto& c = cursors[previous];
            while (c.first<c.last) finish(c.first++);
        }
    }
};
} // namespace ends

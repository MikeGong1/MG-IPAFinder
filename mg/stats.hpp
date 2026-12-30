#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace ends {
using Depth = std::int32_t;
using Sum = std::int64_t;
constexpr double missing = std::numeric_limits<double>::quiet_NaN();

inline double round3(double x) {
    // 原表达式中的比值为 numpy.float64，按偶数舍入。
    return std::nearbyint(x * 1000.) / 1000.;
}

template<class T>
double mean(const T* data, int n) {
    if (!n) return missing;
    return double(std::accumulate(data, data+n, Sum{0})) / n;
}

inline double highest_mean(Depth* data, int n, int k) {
    if (n > k) std::nth_element(data, data+k, data+n, std::greater<Depth>());
    return mean(data, std::min(n, k));
}

// 与 np.mean(残差 ** 2) 相同的 FP64 归约顺序。左右片段先拼接再求均值，
// 不能分别归约后相加。按位置取均值即可避免构造三份临时向量。
template<class T>
double squares(const T* x, int n, int cut, double left, double right) {
    if (n > 128) {
        int m = n / 2 / 8 * 8;
        return squares(x, m, cut, left, right) + squares(x+m, n-m, cut-m, left, right);
    }
    auto term = [&](int i) {
        double d = x[i] - (i < cut ? left : right);
        return d*d;
    };
    int i = 0;
    double total = -0.;
    if (n >= 8) {
        double lane[8];
        for (int j=0; j<8; ++j) lane[j] = term(j);
        for (i=8; i+7<n; i+=8)
            for (int j=0; j<8; ++j) lane[j] += term(i+j);
        total = ((lane[0]+lane[1])+(lane[2]+lane[3])) +
                ((lane[4]+lane[5])+(lane[6]+lane[7]));
    }
    for (; i<n; ++i) total += term(i);
    return total;
}

template<class T>
double mse(const T* x, int n, int cut, double left, double right) {
    return squares(x,n,cut,left,right) / n;
}

struct Split {
    int point = -1;
    double ratio = missing;
};

// 严格小于才更新，保留第一个最小值及首个 NaN 的原行为。
template<class T>
Split best_split(const T* x, int n, const std::vector<int>& cuts) {
    Sum total = std::accumulate(x, x+n, Sum{0});
    const double avg = double(total)/n;
    const double global = mse(x, n, n, avg, avg);
    Split best;
    Sum prefix = 0;
    int prev = 0;
    for (int k : cuts) {
        if (k >= n) continue;
        if (k < prev) { prev=0; prefix=0; }
        prefix = std::accumulate(x+prev,x+k,prefix);
        prev = k;
        double ratio = mse(x,n,k,double(prefix)/k,double(total-prefix)/(n-k))/global;
        if (best.point < 0 || ratio < best.ratio) best = {k, ratio};
    }
    return best;
}

struct Tss {
    int length = -1;
    Split best;
};

inline Tss proximal(const std::vector<Sum>& x, const std::vector<int>& points) {
    auto order = points;
    std::sort(order.begin(),order.end(),std::greater<int>());
    int n = int(x.size());
    for (int k : order) {
        if (k >= n) throw std::runtime_error("DATTSS 下游区间为空");
        double down = mean(x.data()+k, n-k);
        double up = mean(x.data(), k);
        int until = n - (n-k > 30 ? 30 : n-k > 10 ? 10 : 0);
        int count = std::count_if(x.begin()+k,x.begin()+until,
                                  [t=Sum(down/3)](Sum d){ return d > t; });
        if (down/up < .05 || double(count)/(until-k) < .7) n = k;
    }
    return {n,best_split(x.data(),n,points)};
}

inline double distal(Depth* x, int n, int k) {
    double common = highest_mean(x,k,30);
    if (!(common > 20)) return missing;
    int dis = std::min(std::max(k,100),(n-k)/2);
    double ratio = round3(highest_mean(x+k,n-k,dis)/common);
    return ratio < 1 ? ratio : missing;
}

// 列出原网格的全部候选，用整数矩给平方损失求下界。最终胜者一定用
// 原 FP64 残差逐项计算。精确平局按原遍历顺序，常数覆盖仍返回首个 NaN。
inline Split ipa_split(const Depth* x, int n) {
    using Wide = __uint128_t;
    struct Moments {
        Sum s=0;
        Wide q=0;
        void add(Sum v) { s+=v; q+=Wide(v*v); }
        double loss(int len) const { return double(q*len-Wide(s)*s)/len; }
    };
    struct Candidate { int point; Sum sum; double lower; };
    // n>=201，步长 floor(n/50)，网格不超过 50 项。
    Candidate candidates[50];
    Moments total, prefix;
    for (int i=0;i<n;++i) total.add(x[i]);
    if (total.q*n==Wide(total.s)*total.s) return {50,missing};
    double avg=double(total.s)/n;
    double global=mse(x,n,n,avg,avg);
    int count=0, start=0, seed=0;
    for (int k=50;k<n;k+=n/50) {
        while (start<k) prefix.add(x[start++]);
        Moments other{total.s-prefix.s,total.q-prefix.q};
        double estimate=(prefix.loss(k)+other.loss(n-k))/n/global;
        // 任意 FP64 均值的实数残差平方和不小于分段最小二乘损失。
        // 非负归约最多 n-1 次加法，平方、除法与下界换算的舍入向下包住。
        double lower=estimate*(1-(n+10.)*std::numeric_limits<double>::epsilon());
        candidates[count]={k,prefix.s,lower};
        if (lower<candidates[seed].lower) seed=count;
        ++count;
    }
    auto evaluate=[&](Candidate c) {
        int k=c.point;
        double ratio=mse(x,n,k,double(c.sum)/k,double(total.s-c.sum)/(n-k))/global;
        return Split{k,ratio};
    };
    auto best=evaluate(candidates[seed]);
    for (int i=0;i<count;++i) {
        if (i==seed || candidates[i].lower>best.ratio) continue;
        auto curr=evaluate(candidates[i]);
        if (curr.ratio<best.ratio || (curr.ratio==best.ratio && curr.point<best.point))
            best=curr;
    }
    return best;
}

inline double fraction(const Depth* x, int n, double threshold) {
    return double(std::count_if(x,x+n,[=](Depth d){return d>threshold;}))/n;
}

inline double ipui(double abundance, double exon) {
    if (!(exon > 25) || abundance == 0) return missing;
    double value = round3(abundance/exon + .001);
    return value > 1 ? missing : value;
}
} // namespace ends

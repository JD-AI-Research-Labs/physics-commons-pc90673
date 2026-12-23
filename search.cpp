// Variational search for PC-90673. The final inequality is integer arithmetic.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <cmath>
#include <fstream>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <stdexcept>
using namespace std;
using Word = uint64_t;
using Vec = vector<double>;
struct Entry {int row, a;};
Word rev(Word w) {
    Word v=0;
    for (;w;w>>=2) v=4*v+(w&3);
    return v;
}
int size_of(Word w) {
    int k=0;
    for (;w;w>>=2) ++k;
    return k;
}
bool eligible(Word w) {
    int parity=0;
    for (;w;w>>=2) parity^=1<<(w&3);
    return (parity & 14)==8;
}
// Generate the half of the antisymmetric translation sum on words w > rev(w).
// Coefficients in 8 i[H, .]. One site must anticommute and one must commute.
template<class Emit> void apply_to(Word w, Emit emit) {
    int n=size_of(w);
    if(n>25) throw runtime_error("word length");
    w <<= 4;
    for(int h=0;h<4;++h) {
        int d=h==3 ? 2 : 1, p=min(h+1,3);
        int coeff=h<2 ? 8 : h==2 ? -6 : -4;
        for(int i=2-d;i<2+n;++i) {
            int j=i+d, u=(w>>(2*i))&3, v=(w>>(2*j))&3;
            bool a=u&&u!=p, b=v&&v!=p;
            if(a==b) continue;
            Word out=w^(Word(p)<<(2*i))^(Word(p)<<(2*j));
            while(!(out&3)) out>>=2;
            Word flip=rev(out);
            if(out==flip) continue;
            int sign=((a?u:v)==p%3+1 ? 1 : -1);
            emit(max(out,flip),out>flip ? coeff*sign : -coeff*sign);
        }
    }
}
struct Search{
    vector<Word> words,rows;
    unordered_set<Word> seen;
    unordered_map<Word,int> idx;
    vector<Entry> nz;
    vector<size_t> end={0};
    Vec x,scale;
    void add(Word w) {
        if(w<=rev(w)||!seen.emplace(w).second) return;
        words.push_back(w);
        x.push_back(0);
        int sq=0;
        apply_to(w,[&](Word r,int a){
            auto it=idx.emplace(r,int(rows.size()));
            if(it.second) rows.push_back(r);
            nz.push_back({it.first->second,a});
            sq+=a*a;
        });
        end.push_back(nz.size());
        scale.push_back(1.0/max(1,sq));
    }
    void multiply(const Vec &v,Vec &r) const {
        fill(r.begin(),r.end(),0);
        for(size_t i=0;i<v.size();++i)
            for(size_t k=end[i];k<end[i+1];++k) r[nz[k].row]+=v[i]*nz[k].a;
    }
    double gradient(const Vec &r,Vec &g) const {
        double norm=0;
        for(size_t i=0;i<words.size();++i){
            double s=0;
            for(size_t k=end[i];k<end[i+1];++k) s+=r[nz[k].row]*nz[k].a;
            g[i]=scale[i]*s;norm+=s*g[i];
        }
        return norm;
    }
    static double norm2(const Vec &v){
        double s=0;
        for(auto a:v) s+=a*a;
        return s;
    }
    void optimize(int count,int grow){
        cerr<<"columns "<<words.size()<<" rows "<<rows.size()<<" terms "<<nz.size()<<endl;
        Vec r(rows.size()),t(rows.size()),g(x.size());
        multiply(x,r);
        for(auto &a:r)a=-a;
        r[idx.at(9)]+=1;
        double b=gradient(r,g);
        Vec p=g;
        for(int k=0;k<count && b>1e-20;++k){
            multiply(p,t);
            double alpha=b/norm2(t);
            for(size_t j=0;j<x.size();++j) x[j]+=alpha*p[j];
            for(size_t j=0;j<r.size();++j) r[j]-=alpha*t[j];
            double c=gradient(r,g);
            for(size_t j=0;j<x.size();++j)p[j]=g[j]+(c/b)*p[j];
            b=c;
            if(k%25==24)cerr<<"step "<<k+1<<" approx "<<norm2(r)/2<<endl;
        }
        if(!grow)return;
        // Score absent columns by the gradient, using skew symmetry.
        unordered_map<Word,double> a;
        for(size_t j=0;j<r.size();++j) if(abs(r[j])>1.5e-5 && size_of(rows[j])<=21) {
            apply_to(rows[j],[&](Word w,int v){
                if(!seen.count(w))a[w]+=r[j]*v;
            });
        }
        vector<pair<double,Word>> pool;
        for(auto &i:a)pool.emplace_back(-abs(i.second),i.first);
        size_t k=min(pool.size(),size_t(grow));
        partial_sort(pool.begin(),pool.begin()+k,pool.end());
        for(size_t j=0;j<k;++j)add(pool[j].second);
    }
    void report() const {
        const long long S=100000000;
        vector<long long> r(rows.size());
        r[idx.at(9)]=S;
        ofstream out("trial.txt");
        for(size_t i=0;i<x.size();++i){
            if(!isfinite(x[i])||abs(x[i])>50)throw runtime_error("coefficient");
            long long y=llround(S*x[i]);
            if(y)out<<words[i]<<" "<<y<<"\n";
            for(size_t k=end[i];k<end[i+1];++k) r[nz[k].row]-=y*nz[k].a;
        }
        double s=0;
        for(auto y:r)s+=double(y)*double(y);
        cerr<<"final "<<s/(2.0*S*S)<<endl;
    }
};
int main(){
    Search m;
    for(Word i=1;i<(Word(1)<<20);++i) if((i&3)&&eligible(i)) m.add(i);
    m.optimize(85,20000);
    m.optimize(70,30000);
    m.optimize(70,40000);
    m.optimize(70,60000);
    m.optimize(65,80000);
    m.optimize(65,100000);
    m.optimize(65,110000);
    m.optimize(65,125000);
    m.optimize(90,0);
    m.report();
}

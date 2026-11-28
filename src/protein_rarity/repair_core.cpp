// SPDX-License-Identifier: MIT
// Indexed Re-Pair using the exact tie order and final binarisation of the Python reference.
#include <algorithm>
#include <array>
#include <cstdint>
#include <functional>
#include <queue>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using Key=uint64_t;
static Key key(int a,int b){return (Key(a)<<32)|uint32_t(b);}
static int left(Key p){return int(p>>32);}
static int right(Key p){return int(uint32_t(p));}

extern "C" int repair_screen(const char* input,int n,double* out){
 const std::string s(input,n);
 std::set<char> letters(s.begin(),s.end());
 std::vector<char> alphabet(letters.begin(),letters.end());
 const int t=alphabet.size();
 std::array<int,256> codes{};
 for(int i=0;i<t;++i) codes[(unsigned char)alphabet[i]]=i;
 std::vector<int> stream(n),next(n),prev(n);
 std::unordered_map<Key,std::unordered_set<int>> starts;
 for(int i=0;i<n;++i){
   stream[i]=codes[(unsigned char)s[i]];
   next[i]=i+1<n?i+1:-1; prev[i]=i-1;
 }
 for(int i=0;i+1<n;++i) starts[key(stream[i],stream[i+1])].insert(i);
 std::priority_queue<std::pair<int,Key>,std::vector<std::pair<int,Key>>,std::greater<std::pair<int,Key>>> heap;
 for(auto& item:starts) if(item.second.size()>1) heap.emplace(-int(item.second.size()),item.first);
 std::unordered_map<Key,int> ids;
 std::vector<Key> rules(t);
 std::vector<int> lengths(t,1),depth(t,0);
 auto binary=[&](Key p){
   auto it=ids.find(p);
   if(it!=ids.end()) return it->second;
   int i=rules.size();
   ids.emplace(p,i);
   rules.push_back(p);
   lengths.push_back(lengths[left(p)]+lengths[right(p)]);
   depth.push_back(1+std::max(depth[left(p)],depth[right(p)]));
   return i;
 };
 while(!heap.empty()){
   auto item=heap.top();heap.pop();
   Key pair=item.second;
   auto& pos=starts[pair];
   if(-item.first!=int(pos.size())) continue;
   std::vector<int> sorted(pos.begin(),pos.end()),occ;
   std::sort(sorted.begin(),sorted.end());
   int skipped=-1;
   for(int i:sorted) if(i!=skipped){occ.push_back(i);skipped=next[i];}
   if(occ.size()<2) continue;
   int symbol=binary(pair);
   std::unordered_set<Key> changed;
   for(int a:occ){
     int b=next[a],before=prev[a],after=next[b];
     for(int p:{before,a,b}) if(p>=0 && next[p]>=0){
        Key x=key(stream[p],stream[next[p]]);
        if(starts[x].erase(p)!=1) return 1;
        changed.insert(x);
     }
     stream[a]=symbol;next[a]=after;
     if(after>=0) prev[after]=a;
     for(int p:{before,a}) if(p>=0 && next[p]>=0){
        Key x=key(stream[p],stream[next[p]]);
        starts[x].insert(p);changed.insert(x);
     }
   }
   for(Key x:changed) if(starts[x].size()>1) heap.emplace(-int(starts[x].size()),x);
 }
 std::vector<int> skeleton;
 for(int i=0;i>=0;i=next[i]) skeleton.push_back(stream[i]);
 while(skeleton.size()>1){
    std::vector<int> merged;
    for(size_t i=0;i<skeleton.size();i+=2) merged.push_back(i+1<skeleton.size()?binary(key(skeleton[i],skeleton[i+1])):skeleton[i]);
    skeleton.swap(merged);
 }
 const int root=skeleton[0];
 std::vector<int> refs(rules.size(),0),deps(rules.size(),0);
 refs[root]=1;
 int active=0,reusable=0,event=0,shared=0,largest=0;
 std::vector<int> ds;
 for(int i=rules.size()-1;i>=t;--i) if(refs[i]){
    ++active;
    ds.push_back(depth[i]);
    if(refs[i]>1){++reusable;event+=refs[i]-1;largest=std::max(largest,lengths[i]);}
    if(deps[i]>1) ++shared;
    for(int j:{left(rules[i]),right(rules[i])}){refs[j]+=refs[i];++deps[j];}
 }
 int maximal=0,j=0;
 std::vector<std::pair<int,bool>> stack{{root,false}};
 while(!stack.empty()){
    auto [i,covered]=stack.back();stack.pop_back();
    if(i<t){
       if(j>=n || alphabet[i]!=s[j++]) return 2;
    } else {
       if(!covered && refs[i]>1){maximal+=lengths[i];covered=true;}
       stack.emplace_back(right(rules[i]),covered);
       stack.emplace_back(left(rules[i]),covered);
    }
 }
 if(j!=n) return 3;
 std::sort(ds.begin(),ds.end());
 double median=ds.empty()?0:(ds[(ds.size()-1)/2]+ds[ds.size()/2])/2.0;
 std::array<double,9> answer={double(active),double(t),double(reusable),double(event),double(shared),double(depth[root]),double(largest),double(maximal),median};
 std::copy(answer.begin(),answer.end(),out);
 return 0;
}

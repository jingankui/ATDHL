// Adapter around the original Contraction-Hierarchies/CH/ch.h from the user's project.
// Deliberately preserves its ranking, witness search and query semantics.
// It has no persistent CH serialization; use as an explicitly labelled baseline only.
#include "full_index.hpp"
#include <algorithm>
#include <vector>
#include <queue>
#include <unordered_map>
#include <set>
#include <fstream>
#include <ctime>
#include <sstream>
#include <iostream>
namespace atdhl {
namespace old_ch {
using namespace std;
ifstream graph;
#include "../../Contraction-Hierarchies/CH/ch.h"
}
class LegacyOracle final :public DistanceOracle {
 std::unique_ptr<old_ch::CH> ch;Id n;
public:
 LegacyOracle(const std::string& path,Id size):n(size){
  old_ch::graph.open(path);if(!old_ch::graph)throw std::runtime_error("Cannot open legacy CH graph: "+path);
  ch=std::make_unique<old_ch::CH>();
  old_ch::graph.close();
 }
 Weight query(Id u,Id v)override{
  if(u>=n||v>=n)throw std::runtime_error("Legacy CH ID out of range");
  auto ans=ch->Query((int)u+1,(int)v+1);return ans<0?INF:(Weight)ans;
 }
};
std::unique_ptr<DistanceOracle> make_legacy_oracle(const std::string& path,const Graph&g){return std::make_unique<LegacyOracle>(path,g.n);}
}

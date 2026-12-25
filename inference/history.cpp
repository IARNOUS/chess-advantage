// Independent Lichess PGN stream reducer. No player IDs in results.
#include <algorithm>
#include <array>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <tuple>
#include <set>
using namespace std;
using ll=long long;
int floorbin(int x,int w){return x>=0?x/w*w:-((-x+w-1)/w)*w;}
string lower(string s){for(char &c:s)c=tolower((unsigned char)c);return s;}
int rating(const string& s){try{size_t n;int r=stoi(s,&n);return n==s.size()&&r>0&&r<10000?r:-1;}catch(...){return -1;}}
struct Game{
 string event,white,black,wr,br,tc,result,term,lastsan;
 int plies=0,depth=0; bool comment=false,ended=false;
 void moves(const string& line){
  string tok;
  auto flush=[&](){
   if(tok.empty())return;
   if(tok=="1-0"||tok=="0-1"||tok=="1/2-1/2"||tok=="*"){ended=true;tok.clear();return;}
   size_t i=0;while(i<tok.size()&&(isdigit((unsigned char)tok[i])||tok[i]=='.'))++i;
   // A result token is handled above; support SAN attached to move numbers.
   if(i<tok.size()&&!ended&&tok[i]!='$'&&tok[i]!='!'&&tok[i]!='?'&&tok[i]!='%'){++plies;lastsan=tok.substr(i);}
   tok.clear();
  };
  for(char c:line){
   if(comment){if(c=='}')comment=false;continue;}
   if(c=='{'){flush();comment=true;continue;}
   if(c=='('){flush();++depth;continue;}
   if(c==')'){flush();if(depth>0)--depth;continue;}
   if(depth)continue;
   if(c==';'){flush();break;}
   if(isspace((unsigned char)c)){flush();continue;}
   tok+=c;
  }flush();
 }
 void tag(const string& l){
  auto sp=l.find(' '),q=l.find('"'),r=l.rfind('"');
  if(sp==string::npos||q==string::npos||r<=q)return;
  string k=l.substr(1,sp-1),v=l.substr(q+1,r-q-1);
  if(k=="Event")event=v;else if(k=="WhiteTitle")white=v;else if(k=="BlackTitle")black=v;
  else if(k=="WhiteElo")wr=v;else if(k=="BlackElo")br=v;else if(k=="TimeControl")tc=v;
  else if(k=="Result")result=v;else if(k=="Termination")term=v;
 }
 string cause()const{
  if(lower(term)=="time forfeit")return "clock";
  if(lower(term)!="normal")return "other";
  if(result=="1/2-1/2")return "board_draw";
  if(result!="1-0"&&result!="0-1")return "unknown";
  string s=lastsan;while(!s.empty()&&(s.back()=='!'||s.back()=='?'))s.pop_back();
  return !s.empty()&&s.back()=='#'?"checkmate":"normal_decisive_nonmate";
 }
 bool bot()const{return white=="BOT"||black=="BOT";}
 bool tournament()const{auto e=lower(event);return e.find("tournament")!=string::npos||e.find("arena")!=string::npos||e.find("swiss")!=string::npos;}
 bool allowed()const{return lower(term)=="normal"||lower(term)=="time forfeit";}
};
const set<string> controls={"60+0","180+0","180+2","300+0","600+0","600+5"};
#include <unordered_map>
#include <cstdint>
struct Past{
 unsigned char days[3][32]={};
 int record(int pool,int day){
  int n=0;
  for(int i=1;i<day;i++)n+=days[pool][i];
  if(day>=1&&day<=30&&days[pool][day]<255)days[pool][day]++;
  return n;
 }
};
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 unordered_map<string,uint32_t> ids;
 auto id=[&](string s){
    if(s.empty()||s=="?")throw runtime_error("missing id");
    return ids.emplace(lower(s),ids.size()).first->second;
 };
 unordered_map<string,Past> hist;
 string date,line,a,b;Game g;bool active=false;
 long long all=0,kept=0;
 ofstream out("history.bin",ios::binary);
 const map<string,unsigned> cs={{"60+0",0},{"180+0",1},{"180+2",2},{"300+0",3},{"600+0",4},{"600+5",5}};
 auto finish=[&](){
  if(!active)return;
  ++all;
  if(all%5000000==0)cerr<<"processed "<<all<<"\n";
  if(!controls.count(g.tc)||g.bot()||g.tournament()||!g.allowed())return;
  if(g.result!="1-0"&&g.result!="0-1"&&g.result!="1/2-1/2")return;
  int w=rating(g.wr),v=rating(g.br),gap=w-v;
  if(w<0||v<0)return;
  int day=date.size()==10&&date.substr(0,8)=="2025.09."?stoi(date.substr(8)):0;
  if(day<1||day>30)day=0;
  int pool=cs.at(g.tc)==0?0:cs.at(g.tc)<4?1:2;
  int pw=0,pb=0;
  if(g.plies>0){
   pw=hist[lower(a)].record(pool,day);
   pb=hist[lower(b)].record(pool,day);
  }
  if(gap< -400||gap>=400)return;
  unsigned status=day>=16&&g.plies>0?(min(pw,pb)>=10?2:1):0;
  int band=floorbin(w+v,400)/2;
  if(band<800||band>=2200)return;
  string cause=g.cause();
  uint32_t k=cause=="checkmate"?1:cause=="normal_decisive_nonmate"?2:cause=="board_draw"?3:4;
  uint32_t row[9]={id(a),id(b),cs.at(g.tc),uint32_t(band),uint32_t(floorbin(gap,gap>=-200&&gap<200?25:50)+400),k,uint32_t(g.result=="1-0"),uint32_t(g.plies),status};
  out.write(reinterpret_cast<char*>(row),sizeof row);++kept;
 };
 while(getline(cin,line)){
  if(!line.empty()&&line.back()=='\r')line.pop_back();
  if(line.rfind("[Event ",0)==0){finish();g=Game{};a=b=date="";active=true;}
  if(!active||line.empty())continue;
  if(line[0]=='['){
   if(line.rfind("[White \"",0)==0)a=line.substr(8,line.rfind('"')-8);
   else if(line.rfind("[Black \"",0)==0)b=line.substr(8,line.rfind('"')-8);
   else if(line.rfind("[UTCDate \"",0)==0)date=line.substr(10,line.rfind('"')-10);
   else g.tag(line);
  }else if(!g.bot()&&!g.tournament()&&g.allowed()&&controls.count(g.tc))g.moves(line);
 }
 finish();out.close();
 if(!out||cin.bad()||all!=87049890)throw runtime_error("archive incomplete");
 cout<<"verified raw count "<<all<<" selected "<<kept<<" players "<<ids.size()<<"\n";
}

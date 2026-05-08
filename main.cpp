#include<fstream>
#include<iostream>
using namespace std;
struct edge {
struct vertex * Vertex;
int weight;
edge * nextedge;
edge(edge * e = 0, struct vertex * v = 0, int w = 0)
{ Vertex = v; weight = w; nextedge = e;}
};
struct vertex {
char name;
vertex * nextvertex;
edge * edgelist;
int index;
bool final;
vertex * pre;
vertex(char n = '\0', vertex * v = 0)
{ name = n; nextvertex = v; edgelist = 0; index = -1; final = false; pre = 0;}
};
int main(){
char input_file[128];
cout << "In what file is the data for the graph contained?\n> ";
cin.getline(input_file, 128);
ifstream infile( input_file );
vertex * graph = 0;
vertex * startptr = 0, * finishptr = 0;
vertex * vptr = 0;
vertex * previous = 0, * current = 0;
vertex * last = 0;
vertex * w = 0;
edge * edgeptr = 0;
int weight;
char start, finish, comma;
bool startnotfound = true, finishnotfound = true;
infile >> start >>comma >> finish >> comma >> weight;
while( !infile.eof() ){
/* supply code to build the edge list */
// insert or locate start vertex in sorted order
previous = 0;
current = graph;
while( current && current->name < start ){
previous = current;
current = current->nextvertex;
}
if( !current || current->name != start ){
vptr = new vertex(start);
vptr->nextvertex = current;
if( previous )
previous->nextvertex = vptr;
else
graph = vptr;
current = vptr;
}
vptr = current; // vptr now points to start vertex
// insert or locate finish vertex in sorted order
previous = 0;
current = graph;
while( current && current->name < finish ){
previous = current;
current = current->nextvertex;
}
if( !current || current->name != finish ){
w = new vertex(finish);
w->nextvertex = current;
if( previous )
previous->nextvertex = w;
else
graph = w;
current = w;
}
// add edge from start (vptr) to finish (current)
vptr->edgelist = new edge( vptr->edgelist, current, weight );
infile >> start >>comma >> finish >> comma >> weight;
}
// Output the graph
vptr = graph;
while( vptr ){
cout << vptr->name << '\n';
edgeptr = vptr->edgelist;
while( edgeptr ){
cout << " Edge to " << edgeptr->Vertex->name
<< " with weight " << edgeptr->weight << '\n';
edgeptr = edgeptr->nextedge;
}
vptr = vptr->nextvertex;
}
// From where to where
cout << "From where: ";
cin >> start;
cout <<"to where: ";
cin >> finish;
vertex * s = graph;
startptr = finishptr = 0;
while( s ){
if( s->name == start ){
startptr = s;
}
if (s->name == finish ){
finishptr = s;
}
s = s->nextvertex;
}
if( !startptr ){
return 1;
cout << "Start point given is not a valid vertex.\n";
}
if( !finishptr ){
return 1;
cout << "Finish point given is not a valid vertex.\n";
}
last = startptr;
last->index = 0;
last->final = true;
while( !(finishptr->final) ){
/* supply code to search for shortest path */
// relax all edges from 'last'
edgeptr = last->edgelist;
while( edgeptr ){
w = edgeptr->Vertex;
if( !w->final &&
( w->index == -1 || w->index > last->index + edgeptr->weight ) ){
w->index = last->index + edgeptr->weight;
w->pre = last;
}
edgeptr = edgeptr->nextedge;
}
// find non-final vertex with smallest tentative index
weight = -1; // reuse 'weight' as minimum index
w = 0;
vptr = graph;
while( vptr ){
if( !vptr->final && vptr->index != -1 &&
( weight == -1 || vptr->index < weight ) ){
weight = vptr->index;
w = vptr;
}
vptr = vptr->nextvertex;
}
if( !w ){
break; // no reachable non-final vertex remains
}
w->final = true;
last = w;
}
vptr = finishptr;
if ( vptr->pre )
while( vptr ){
cout << vptr->name << '\n';
vptr = vptr->pre;
}
else
cout << "No such path.\n";
return 0;
}
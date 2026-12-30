"""Export the same integer constraint columns, including panel separators."""

from generate import wing

BODY = """
void write() {
    for(unsigned index=0; index<49;++index){
        auto cols=local(index,true,true);
        std::stable_sort(cols.begin(),cols.end(),
            [](const Terms& a, const Terms& b){return a.size()<b.size();});
        for(const auto& terms:cols) {
            for(const auto& [i,x]:integral(terms,false)) std::cout<<i<<' '<<x<<' ';
            std::cout<<'\\n';
        }
        std::cout<<"panel "<<index<<std::endl;
    }
}
}
int main(){write();}
"""


def emit(body):
    raw = wing(False)
    print(raw[: raw.index("void rank(")])
    print(body)


if __name__ == "__main__":
    emit(BODY)

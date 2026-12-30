#!/usr/bin/env bash
set -eu
ulimit -v 2097152
for base in coupled tail;do
    sed '/^struct Edge/,$d' "$common/$base.cpp" > "$common/$base-count.cpp"
    cat >> "$common/$base-count.cpp" <<'CPP'
}
int main(int argc,char** argv){
    if(argc!=2)return 1;
    for(unsigned i=0;i<std::stoul(argv[1]);++i){
        auto dict=PgDictionary::make(panel(i/5,i%5),{21,933,10000000,1000000,2000000000});
        if(!dict)return 2;
        std::cout<<dict->data().cells.front().columns.size()<<std::endl;
    }
}
CPP
    g++-14 -std=c++23 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -I../../../../core -isystem "$inc" "$common/$base-count.cpp" "$build/libuvlas_operators.a" -static-libstdc++ -o "$common/$base-count"
    if [ "$base" = coupled ];then n=80;else n=35;fi
    timeout 2400 "$common/$base-count" "$n" > "$common/$base.count"
done

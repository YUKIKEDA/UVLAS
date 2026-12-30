}
int main(int argc, char** argv) {
    if(argc!=3)return 1;
    prefix=argv[1];
    unsigned n=std::stoul(argv[2]);
    for (unsigned i=0;i<n;++i){
        std::vector<Terms> kept;
        for(unsigned j=0;j<5;++j)panel_data(5*i+j,kept);
        if(kept.size()!=1595)return 2;
        std::ofstream output(prefix+std::to_string(i)+".full");
        for(const auto& column:kept){
            for(const auto& [key,value]:integral(column,false))
                output<<key<<' '<<value<<' ';
            output<<'\n';
        }
        output.close();
        if(!output)return 3;
        std::cout<<i<<std::endl;
    }
}

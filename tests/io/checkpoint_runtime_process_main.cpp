#if defined(_WIN32) && defined(_MSC_VER)
extern "C" __declspec(dllimport) int run_checkpoint_runtime_process(int argc, char** argv);

int main(int argc, char** argv) {
    return run_checkpoint_runtime_process(argc, argv);
}
#endif

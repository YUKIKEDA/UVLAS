// Checks: R-05
#include "owned.hpp"

#include <vector>

int main() {
    r05::meter.enabled = true;
    {
        std::vector<unsigned> data(3);
        data.reserve(7);
        const auto array = r05::owned<char>(9);
        array[0] = 'x';
        if (data.capacity() != 7 || r05::meter.calls != 3)
            return 1;
    }
    r05::meter.enabled = false;
    const auto ignored = r05::owned<char>(10);
    ignored[0] = 'x';
    if (r05::meter.bytes != 10 * sizeof(unsigned) + 9 || r05::meter.calls != 3)
        return 2;
    r05::meter.enabled = true;
    r05::forecast(90, 102, "a", 1);
    r05::forecast(60, 105, "b", 2);
    r05::forecast(98, 100, "c", 3);
    if (r05::meter.external != 98 || r05::meter.forecast != 105 || r05::meter.line != 3)
        return 3;
    return 0;
}

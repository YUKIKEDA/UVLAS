#pragma once
#include "structure/pg_partition.hpp"

namespace uvlas::structure::partition_detail {
using Q = Rational;
using Point = PgPoint;
using Z = boost::multiprecision::cpp_int;
using numeric::Code;
struct Work {
    PgPartitionLimits limits{};
    const std::stop_token& stop;
    PgPartitionData& out;
    void visit(std::uint64_t n = 1) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (n > limits.visits - out.visits)
            throw Code::ResourceExceeded;
        out.visits += n;
    }
    void record(std::uint64_t n = 1) {
        visit();
        if (n > limits.records - out.records)
            throw Code::ResourceExceeded;
        out.records += n;
    }
    void check(const Q& x) {
        visit();
        if (boost::multiprecision::msb(denominator(x)) >= limits.integer_bits ||
            (x != 0 && boost::multiprecision::msb(abs(numerator(x))) >= limits.integer_bits))
            throw Code::ResourceExceeded;
    }
    void check(const Point& p) {
        check(p.s);
        check(p.t);
    }
};
inline Q cross(const Point& a, const Point& b, const Point& c) {
    return (b.s - a.s) * (c.t - a.t) - (b.t - a.t) * (c.s - a.s);
}
inline bool between(const Point& a, const Point& b, const Point& p) {
    return cross(a, b, p) == 0 && (p.s - a.s) * (p.s - b.s) <= 0 && (p.t - a.t) * (p.t - b.t) <= 0;
}
void arrange(Work&);
void identity(Work&);
} // namespace uvlas::structure::partition_detail

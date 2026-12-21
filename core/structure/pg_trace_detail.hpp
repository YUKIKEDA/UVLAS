#pragma once
#include "structure/pg_trace.hpp"

#include <new>
#include <stdexcept>
namespace uvlas::structure::trace_detail {
using Q = Rational;
using numeric::Code;
using numeric::Failure;
using Size = std::uint64_t;
struct Work {
    PgTraceLimits cap{};
    const std::stop_token& stop;
    Size actions{}, bytes{};
    void charge(Size n = 1) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (n > cap.actions - actions)
            throw Code::ResourceExceeded;
        actions += n;
    }
    template <class T>
    void reserve(Size n) {
        charge();
        if (n > (cap.bytes - bytes) / sizeof(T))
            throw Code::ResourceExceeded;
        bytes += n * sizeof(T);
    }
    void check(const Q& x) {
        charge();
        if (boost::multiprecision::msb(denominator(x)) >= cap.integer_bits ||
            (x != 0 && boost::multiprecision::msb(abs(numerator(x))) >= cap.integer_bits))
            throw Code::ResourceExceeded;
    }
};
template <class F>
auto attempt(const F& run) noexcept -> numeric::Result<decltype(run())> {
    try {
        return run();
    } catch (const Failure& f) {
        return std::unexpected(f);
    } catch (Code c) {
        return std::unexpected(Failure(c, "pg.trace"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(Failure(Code::ResourceExceeded, "pg.trace.bytes"));
    } catch (const std::length_error&) {
        return std::unexpected(Failure(Code::ResourceExceeded, "pg.trace.size"));
    } catch (...) {
        return std::unexpected(Failure(Code::RankUnresolved, "pg.trace.arithmetic"));
    }
}
void assemble(PgTraceData&, const PgTraceSide&, const PgTraceSide*, Work&);
} // namespace uvlas::structure::trace_detail

#pragma once

#include <uvlas/io/case_schema.hpp>

namespace uvlas::io::detail {

[[nodiscard]] bool same_identity(const SchemaIdentity&, const SchemaIdentity&) noexcept;

} // namespace uvlas::io::detail

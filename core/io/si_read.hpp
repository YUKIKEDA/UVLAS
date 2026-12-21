#pragma once
#include "io/document.hpp"
#include "io/unit_recipe.hpp"
namespace uvlas::io::read_detail {
Units read_units(NodeView root);
SiRecipe read_value(NodeView field, Units units, Dimension dim, TokenLimits limits);
} // namespace uvlas::io::read_detail

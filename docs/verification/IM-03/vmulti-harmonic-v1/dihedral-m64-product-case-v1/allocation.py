#!/usr/bin/env python3
"""Account for the principal product payloads before the formal solve."""
import json

physical_rows, reduced_rows, release_columns, rank = 16384, 8192, 256, 128
payload = {
    "real_base_and_factor_original_copy": 2 * 8 * reduced_rows**2,
    "complex_uv_copies_and_y": 5 * 16 * reduced_rows * rank,
    "original_finite_wake_update_enclosures": 32 * physical_rows * release_columns,
    "complex_schur_coefficients": 16 * rank**2,
}
eigen = 24 * reduced_rows**2 + 64 * reduced_rows + 48 * rank**2 + 128 * rank
print(json.dumps({
    "original_rows": physical_rows,
    "even_rows": reduced_rows,
    "original_release_columns": release_columns,
    "even_release_columns": rank,
    "payload_bytes_known_lower": payload,
    "payload_bytes_known_total_lower": sum(payload.values()),
    "eigen_backend_forecast_bytes": eigen,
    "original_dense_interval_table_avoided_bytes": 32 * physical_rows**2,
}, indent=2))

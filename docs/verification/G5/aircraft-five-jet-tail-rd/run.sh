#!/usr/bin/env bash
set -eu
bash web.sh &
worker=$!
bash tail.sh
wait "$worker"
bash collect.sh

wait_group() {
    local status=0 pid
    for pid in "${jobs[@]}";do wait "$pid" || status=1;done
    jobs=()
    if ((status));then exit 1;fi
}

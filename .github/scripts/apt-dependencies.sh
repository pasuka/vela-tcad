#!/usr/bin/env bash
set -euo pipefail

packages=(
    build-essential ccache cmake ninja-build pkg-config patchelf
    libsuitesparse-dev libopenblas-pthread-dev libmetis-dev libhdf5-dev libzstd-dev
    libboost-dev libspdlog-dev libeigen3-dev nlohmann-json3-dev catch2
    libglu1-mesa python3-venv python3 python3-pil python3-numpy python3-h5py
    python3-jsonschema
)
case "${2:-dependencies}" in
    dependencies)
        prefix=vela-apt
        install_options=()
        ;;
    gcc16)
        prefix=vela-gcc16
        packages=(g++-16)
        install_options=(--no-install-recommends)
        ;;
    *)
        echo "Unknown APT package group: $2" >&2
        exit 2
        ;;
esac
cache="$RUNNER_TEMP/$prefix-debs"
manifest="$RUNNER_TEMP/$prefix-debs.sha256"
archives="$RUNNER_TEMP/$prefix-install"
apt_archives=(-o "Dir::Cache::archives=$archives")

case "${1:-}" in
    plan)
        mkdir -p "$cache" "$archives"
        if [[ $prefix == vela-gcc16 ]]; then
            # Keep the same repository selection as setup-gcc@v2.
            sudo add-apt-repository --yes --no-update ppa:ubuntu-toolchain-r/test
        fi
        sudo apt-get update
        # Resolve dependencies against the current runner and signed APT indexes.
        LC_ALL=C apt-get "${apt_archives[@]}" -o Acquire::ForceHash=sha256 \
            --print-uris --download-only --yes "${install_options[@]}" install "${packages[@]}" |
            awk -v quote="'" '
                substr($0, 1, 1) == quote {
                    if ($2 !~ /^[A-Za-z0-9][A-Za-z0-9_.+%:~-]*\.deb$/ ||
                        $4 !~ /^SHA256:[0-9a-f]+$/ || length($4) != 71) exit 1
                    print substr($4, 8) "  " $2
                }
            ' | sort -u > "$manifest"
        echo "key=$(sha256sum "$manifest" | cut -d' ' -f1)" >> "$GITHUB_OUTPUT"
        ;;
    install)
        restored=0
        while read -r digest name; do
            from="$cache/$name"
            if [[ -f $from && ! -L $from ]] &&
               printf '%s  %s\n' "$digest" "$from" | sha256sum --check --status; then
                cp -- "$from" "$archives/$name"
                restored=$((restored + 1))
            fi
        done < "$manifest"
        if [[ $prefix == vela-gcc16 ]]; then
            printf 'Verified GCC package archives restored: %s/%s\n' "$restored" "$(wc -l < "$manifest")"
        fi
        sudo DEBIAN_FRONTEND=noninteractive apt-get "${apt_archives[@]}" \
            -o APT::Keep-Downloaded-Packages=true --yes "${install_options[@]}" install "${packages[@]}"
        # A partial cache hit can include older package versions. Save only the
        # archives verified against the manifest for this resolver transaction.
        find "$cache" -maxdepth 1 -name '*.deb' -type f -delete
        saved=0
        while read -r digest name; do
            from="$archives/$name"
            if [[ -f $from ]] &&
               printf '%s  %s\n' "$digest" "$from" | sha256sum --check --status; then
                cp -fT --remove-destination -- "$from" "$cache/$name"
                saved=$((saved + 1))
            fi
        done < "$manifest"
        if [[ $prefix == vela-gcc16 ]]; then
            # Preserve the action's compiler aliases for subsequent CMake steps.
            gcc="$(command -v gcc-16)"
            gxx="$(command -v g++-16)"
            sudo ln -sfn -- "$gcc" /usr/local/bin/cc
            sudo ln -sfn -- "$gcc" /usr/local/bin/gcc
            sudo ln -sfn -- "$gxx" /usr/local/bin/c++
            sudo ln -sfn -- "$gxx" /usr/local/bin/g++
            test "$(/usr/local/bin/gcc -dumpversion)" = 16
            test "$(/usr/local/bin/g++ -dumpversion)" = 16
            if (( saved > 0 && saved == $(wc -l < "$manifest") )); then
                echo 'complete=true' >> "$GITHUB_OUTPUT"
            fi
        fi
        ;;
    *)
        echo "Usage: $0 plan|install [dependencies|gcc16]" >&2
        exit 2
        ;;
esac

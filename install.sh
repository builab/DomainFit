#!/usr/bin/env bash

# Get the directory of the current script
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
echo "$SCRIPT_DIR"

# Make the main and extended Python scripts executable
for script in "$SCRIPT_DIR"/*.py "$SCRIPT_DIR"/ext_scr/*.py; do
    if [ -f "$script" ] && [ ! -x "$script" ]; then
        chmod +x "$script"
    fi
done

echo "Done. Before using DomainFit, run:"
echo "    source $SCRIPT_DIR/source_env.sh"

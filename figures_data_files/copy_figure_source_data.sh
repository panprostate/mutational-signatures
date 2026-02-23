#!/bin/bash

VERBOSE=false

# Read command line arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        --mapping_file)
            MAPPING_FILE="$2"
            shift 2
            ;;
        --output_dir)
            OUTPUT_DIR="$2"
            shift 2
            ;;
        --verbose)
            VERBOSE=true
            shift
            ;;
        *)
            echo "Unknown option $1"
            echo "Usage: $0 --mapping_file <file> --output_dir <dir> [--verbose]"
            exit 1
            ;;
    esac
done

# Check if the input mapping file exists
if [[ ! -f "$MAPPING_FILE" ]]; then
    echo "Error: Mapping file '$MAPPING_FILE' not found"
    exit 1
fi

# Create the output directory if it doesn't exist
mkdir -p "$OUTPUT_DIR"

# Build cp command (add -v if verbose)
CP_CMD="cp -p"
if [[ "$VERBOSE" == true ]]; then
    CP_CMD="$CP_CMD -v"
fi

# Loop over each line in TSV mapping file
awk -F'\t' '{print $1 "\t" $2 }' "$MAPPING_FILE" | while IFS=$'\t' read -r source_file new_file; do
    $CP_CMD $source_file $OUTPUT_DIR/${new_file}
done


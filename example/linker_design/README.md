# Test mutation lists for a designed linker

This example removes chain A residue 37 from a copy of the bundled CRX model
to simulate a designed gap. It reuses the bundled CancerMuts metatable and runs
only mutation-list generation and metadata. No SLURM jobs are needed.

With the Snakemake 7.32.4 environment active, run this from the repository root.
It creates a separate temporary directory and archive for each setting.

```bash
repo="$PWD"
test_root=$(mktemp -d)
fixture="$repo/example/standard/CRX"

for flag in true false; do
    run="$test_root/$flag"
    model_dir="$run/CRX/structure_selection/original_model"
    mkdir -p "$model_dir" "$run/archive/CRX"
    ln -s "$repo/mavisp_templates" "$run/mavisp_templates"
    sed "s/,true$/,$flag/" "$repo/example/linker_design/input.csv" > "$run/input.csv"
    cp "$fixture/cancermuts/metatable_pancancer_CRX.csv" "$fixture/cancermuts/aliases.yaml" "$run/archive/CRX/"
    awk '!(/^(ATOM  |HETATM)/ && substr($0,22,1) == "A" && substr($0,23,4)+0 == 37)' \
        "$fixture/structure_selection/original_model/O43186_36-104.pdb" \
        > "$model_dir/O43186_36-104.pdb"

    python - "$repo/config.yaml" "$run/config.yaml" <<'PY'
import sys
import yaml

with open(sys.argv[1]) as handle:
    config = yaml.safe_load(handle)
config["input"]["path"] = "input.csv"
aggregation = config["modules"]["mutations_aggregation"]
aggregation.pop("mutatex", None)
aggregation["cancermuts"]["folder_name"] = "archive/"
aggregation["mutlist"]["source"] = ":"
with open(sys.argv[2], "w") as handle:
    yaml.safe_dump(config, handle)
PY
done

(
    cd "$test_root/true" || exit 1
    snakemake --snakefile "$repo/Snakefile" --cores 1 \
        CRX/metadata/metadata.yaml --allowed-rules mutlist metadata &&
        grep '^linker_design: true$' CRX/metadata/metadata.yaml
) || exit 1
(
    cd "$test_root/false" || exit 1
    snakemake --snakefile "$repo/Snakefile" --cores 1 \
        CRX/metadata/metadata.yaml --allowed-rules mutlist metadata > run.log 2>&1
    result=$?
    test "$result" -ne 0 && grep -F 'Inconsistencies found. Exiting...' run.log
)
```

With `true`, expect an omission warning for position 37, a mutation list without
that position, and `linker_design: true` in the generated metadata. With `false`,
expect mutation-list generation to stop on the same gap.

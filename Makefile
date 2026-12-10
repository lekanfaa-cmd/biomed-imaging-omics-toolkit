.PHONY: all rnaseq imaging test compare clean
all:      ; python scripts/run_pipeline.py
rnaseq:   ; python scripts/run_pipeline.py --only rnaseq
imaging:  ; python scripts/run_pipeline.py --only imaging
test:     ; pytest -q
compare:  ; python scripts/compare_fiji_python.py
clean:    ; rm -rf results/figures/*.png results/tables/*.csv* prism/*.pzfx

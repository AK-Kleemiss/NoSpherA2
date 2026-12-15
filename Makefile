# `make` runs the one-command build for this OS; `make PRESET=<name>` picks another preset
ifeq ($(OS),Windows_NT)
all:
	powershell -NoProfile -ExecutionPolicy Bypass -File build.ps1 $(PRESET)
else
all:
	sh ./build.sh $(PRESET)
endif
.PHONY: all

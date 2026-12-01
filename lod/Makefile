CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: lod

lod: src/lod.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: lod
	./lod

crosscheck: lod
	python3 -I tools/model.py

clean:
	rm -f lod

.PHONY: all test crosscheck clean

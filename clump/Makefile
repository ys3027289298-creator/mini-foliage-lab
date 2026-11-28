CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: clump

clump: src/clump.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: clump
	./clump

clean:
	rm -f clump

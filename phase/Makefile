CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: phase

phase: src/phase.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: phase
	./phase

clean:
	rm -f phase

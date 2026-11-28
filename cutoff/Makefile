CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: cutoff

cutoff: src/cutoff.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: cutoff
	./cutoff

clean:
	rm -f cutoff

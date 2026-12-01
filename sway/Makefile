CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: sway

sway: src/sway.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: sway
	./sway

clean:
	rm -f sway

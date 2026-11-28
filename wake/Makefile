CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: wake

wake: src/wake.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: wake
	./wake

clean:
	rm -f wake

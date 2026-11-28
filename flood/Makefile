CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: flood

flood: src/flood.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: flood
	./flood

clean:
	rm -f flood

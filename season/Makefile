CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: season

season: src/season.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: season
	./season

clean:
	rm -f season

CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: droplet

droplet: src/droplet.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: droplet
	./droplet

clean:
	rm -f droplet

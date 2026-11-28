CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: ground

ground: src/ground.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: ground
	./ground

clean:
	rm -f ground

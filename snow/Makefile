CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: snow

snow: src/snow.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: snow
	./snow

clean:
	rm -f snow

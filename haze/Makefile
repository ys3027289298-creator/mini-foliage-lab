CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: haze

haze: src/haze.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: haze
	./haze

clean:
	rm -f haze

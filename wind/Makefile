CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: wind

wind: src/wind.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: wind
	./wind

clean:
	rm -f wind

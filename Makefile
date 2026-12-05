CXX      := g++
CXXFLAGS := -std=c++17 -O2 -Wall -Wextra -Wpedantic
LDFLAGS  := -lraylib -lGL -lm -lpthread -ldl -lrt -lX11
TARGET   := MedLookUp

.PHONY: all run clean

all: $(TARGET)

$(TARGET): main.cpp raygui.h
	$(CXX) $(CXXFLAGS) main.cpp -o $(TARGET) $(LDFLAGS)

run: $(TARGET)
	./$(TARGET)

clean:
	rm -f $(TARGET) *.o

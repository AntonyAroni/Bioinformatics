#include "BioSequence.h"
#include <fstream>
#include <iostream>
#include <cctype>

BioSequence::BioSequence(std::string id, std::string seq) : identifier(id), sequence(seq) {}

size_t BioSequence::getLength() const {
    return sequence.length();
}

double BioSequence::calculateGC() const {
    if (sequence.empty()) return 0.0;
    
    double gcCount = 0;
    for (char base : sequence) {
        char upperBase = std::toupper(base);
        if (upperBase == 'G' || upperBase == 'C') {
            gcCount++;
        }
    }
    // (G+C)/(A+T+G+C) * 100 
    return (gcCount / sequence.length()) * 100.0;
}

std::string BioSequence::getID() const {
    return identifier;
}

std::vector<BioSequence> readFASTA(const std::string& filename) {
    std::vector<BioSequence> sequences;
    std::ifstream file(filename);
    std::string line, id, seq;

    if (!file.is_open()) {
        std::cerr << "Error al abrir el archivo: " << filename << std::endl;
        return sequences;
    }

    while (std::getline(file, line)) {
        if (line.empty()) continue;

        if (line[0] == '>') {
            if (!id.empty()) {
                sequences.emplace_back(id, seq);
            }
            id = line.substr(1); // elminar > 
            seq = "";
        } else {
            seq += line;
        }
    }
    // ult secuencia
    if (!id.empty()) {
        sequences.emplace_back(id, seq);
    }

    file.close();
    return sequences;
}

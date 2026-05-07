#include <iostream>
#include <iomanip>
#include "BioSequence.h"

int main() {
    std::string filename = "sequence.fasta";
    std::vector<BioSequence> db = readFASTA(filename);

    if (db.empty()) {
        std::cerr << "no lectura" << std::endl;
        return 1;
    }

    size_t minLen = db[0].getLength();
    size_t maxLen = minLen;
    double totalLen = 0;

    std::cout << std::fixed << std::setprecision(2);
    std::cout << "Resultados:" << std::endl;

    for (const auto& s : db) {
        size_t currentLen = s.getLength();
        double gc = s.calculateGC();

        std::cout << "ID: " << s.getID().substr(0, 15) << "... | ";
        std::cout << "Longitud: " << currentLen << " | ";
        std::cout << "GC: " << gc << "%" << std::endl;

        if (currentLen < minLen) minLen = currentLen;
        if (currentLen > maxLen) maxLen = currentLen;
        totalLen += currentLen;
    }

    std::cout << std::endl;
    std::cout << "Data global: " << std::endl;
    std::cout << "Secuencias procesadas: " << db.size() << std::endl;
    std::cout << "Longitud Mínima: " << minLen << " bp" << std::endl;
    std::cout << "Longitud Máxima: " << maxLen << " bp" << std::endl;
    std::cout << "Longitud Promedio: " << (totalLen / db.size()) << " bp" << std::endl;

    return 0;
}
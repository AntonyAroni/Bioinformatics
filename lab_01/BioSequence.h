#ifndef BIOSEQUENCE_H
#define BIOSEQUENCE_H

#include <string>
#include <vector>

class BioSequence {
private:
    std::string identifier;
    std::string sequence;

public:
    BioSequence(std::string id, std::string seq);
    size_t getLength() const;
    double calculateGC() const;
    std::string getID() const;
};

std::vector<BioSequence> readFASTA(const std::string& filename);

#endif // BIOSEQUENCE_H

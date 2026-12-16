#include <algorithm>
#include <iostream>
#include <vector>

struct Type { int rank, dim, dual; };

int main() {
    std::vector<Type> types{{2,14,4},{4,52,9},{6,78,12},{7,133,18},{8,248,30}};
    for (int rank = 1; rank <= 49; ++rank) {
        types.push_back({rank,rank*(rank+2),rank+1});
        if (rank >= 2) types.push_back({rank,rank*(2*rank+1),rank+1});
        if (rank >= 3) types.push_back({rank,rank*(2*rank+1),2*rank-1});
        if (rank >= 4) types.push_back({rank,rank*(2*rank-1),2*rank-2});
    }
    constexpr int scale = 1000000, budget = 25*scale;
    int maximum = 25;
    for (int level = 4; 12*level-5 <= 49*113; level += 4) {
        int target = 12*level-5;
        std::vector<std::vector<int>> cost(50, std::vector<int>(target+1,budget+1));
        cost[0][0] = 0;
        for (auto [rank,dim,dual] : types) {
            if (dim > target) continue;
            int coord = level/4-dual;
            bool half = coord%2 != 0 && coord <= 1 && 3*level+6 >= 10*dual;
            int price = int(1LL*scale*dim/(1+(half ? 2 : 1)*dual));
            for (int total = rank; total <= 49; ++total) {
                for (int weight = dim; weight <= target; ++weight) {
                    cost[total][weight] = std::min(cost[total][weight],
                        cost[total-rank][weight-dim]+price);
                }
            }
        }
        for (int total = 26; total <= 49; ++total) {
            if (cost[total][target] <= budget) {
                maximum = std::max(maximum,total);
                std::cout << level << ' ' << total << ' ' << cost[total][target] << '\n';
            }
        }
    }
    std::cout << "upper bound: " << maximum << '\n';
}

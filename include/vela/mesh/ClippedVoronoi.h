#pragma once

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace vela::detail {

// Intersect Tri3 with the two bisector half-planes for each vertex site.
template<class Scalar>
std::array<Scalar, 3> clippedVoronoiTriangleAreas(std::array<Eigen::Matrix<Scalar, 2, 1>, 3> corners)
{
    using Point = Eigen::Matrix<Scalar, 2, 1>;
    const Point anchor = corners[0];
    for (auto& corner : corners) corner -= anchor;
    const auto cross = [](const Point& first, const Point& second) {
        return first.x() * second.y() - first.y() * second.x();
    };
    const Scalar area = std::abs(cross(corners[1], corners[2])) / 2;
    if (!(area > 0) || !std::isfinite(area))
        throw std::invalid_argument("Clipped Voronoi volumes require finite, nondegenerate cells");

    std::array<Scalar, 3> shares{};
    for (std::size_t vertex = 0; vertex < corners.size(); ++vertex) {
        // Each line can add one vertex to the convex polygon.
        std::array<Point, 5> polygon;
        std::copy(corners.begin(), corners.end(), polygon.begin());
        std::size_t count = corners.size();
        for (std::size_t other = 0; other < corners.size(); ++other) {
            if (other == vertex) continue;
            const Point normal = corners[other] - corners[vertex];
            const Point midpoint = (corners[other] + corners[vertex]) / 2;
            std::array<Point, 5> clipped;
            std::size_t nextCount = 0;
            for (std::size_t i = 0; i < count; ++i) {
                const auto& first = polygon[i];
                const auto& second = polygon[(i + 1) % count];
                const Scalar sideFirst = (first - midpoint).dot(normal);
                const Scalar sideSecond = (second - midpoint).dot(normal);
                if (sideFirst <= 0)
                    clipped[nextCount++] = first;
                if ((sideFirst < 0 && sideSecond > 0) || (sideFirst > 0 && sideSecond < 0))
                    clipped[nextCount++] = first + (sideFirst / (sideFirst - sideSecond)) * (second - first);
            }
            std::copy_n(clipped.begin(), nextCount, polygon.begin());
            count = nextCount;
        }
        Scalar twiceArea = 0;
        for (std::size_t i = 1; i + 1 < count; ++i)
            twiceArea += cross(polygon[i] - polygon[0], polygon[i + 1] - polygon[0]);
        shares[vertex] = std::abs(twiceArea) / 2;
    }
    const Scalar total = shares[0] + shares[1] + shares[2];
    if (!std::isfinite(total) || std::abs(total / area - 1) > static_cast<Scalar>(1e-10L))
        throw std::invalid_argument("Clipped Voronoi vertex volumes do not close to the triangle area");
    for (auto& share : shares) share *= area / total;
    return shares;
}

} // namespace vela::detail
